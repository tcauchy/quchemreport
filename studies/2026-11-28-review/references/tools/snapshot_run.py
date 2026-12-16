"""Run one report like cli.py, and save the values passed between the stages.

usage: python snapshot_run.py REPO CONFIG.yaml RUN_DIR

The report is written in RUN_DIR/output (output.output_path is replaced). Nothing of the
package is modified: engine.compute_data and engine.generate_report are wrapped from outside,
so that the run is the one of cli.py. Saved in RUN_DIR:

- logdata.json.gz: LogData of every step read (pydantic models, sorted JSON);
- computed_compute.json.gz: ComputedData as returned by compute_data;
- computed_final.json.gz: ComputedData just before generate_report (after the pictures,
  which may add to it);
- run_info.json: host, wall time, CPU time, peak memory (this process and its children,
  e.g. POV-Ray), thread variables, exit status.

Floats are written with repr (all digits). A numpy array of at most MAX_FULL elements is
written in full; a bigger one (grids) as its shape, dtype, sum, sum of |x|, min, max and the
sha256 of its bytes. Temporary folders and RUN_DIR are replaced by <TMP> and <RUN> so that
two runs can be compared.
"""
import dataclasses
import gzip
import hashlib
import json
import math
import os
import re
import resource
import socket
import sys
import time

MAX_FULL = 20000

repo, config_path, run_dir = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
sys.path.insert(0, repo)
os.makedirs(run_dir, exist_ok=True)

import numpy as np  # noqa: E402

TMP_RE = re.compile(r"/tmp/tmp[A-Za-z0-9_]+")


def _float(x):
    x = float(x)
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    return x


def _str(s):
    s = TMP_RE.sub("<TMP>", s).replace(run_dir, "<RUN>")
    return re.sub(r" at 0x[0-9a-f]+", " at 0x?", s)


def plain(obj, seen=None):
    """JSON-able copy of obj (see the module docstring)."""
    if seen is None:
        seen = set()
    if obj is None or isinstance(obj, bool):
        return obj
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        return _float(obj)
    if isinstance(obj, complex):
        return {"re": _float(obj.real), "im": _float(obj.imag)}
    if isinstance(obj, str):
        return _str(obj)
    if isinstance(obj, bytes):
        return {"bytes_sha256": hashlib.sha256(obj).hexdigest(), "len": len(obj)}
    if isinstance(obj, np.ndarray):
        if obj.dtype == object:
            return [plain(x, seen) for x in obj.tolist()]
        if obj.size <= MAX_FULL:
            return {"ndarray": list(obj.shape), "dtype": str(obj.dtype),
                    "values": plain(obj.tolist(), seen)}
        a = np.ascontiguousarray(obj)
        num = a.astype(float) if a.dtype.kind in "biuf" else None
        return {"ndarray": list(a.shape), "dtype": str(a.dtype),
                "sha256": hashlib.sha256(a.tobytes()).hexdigest(),
                "sum": _float(num.sum()) if num is not None else None,
                "abs_sum": _float(np.abs(num).sum()) if num is not None else None,
                "min": _float(num.min()) if num is not None else None,
                "max": _float(num.max()) if num is not None else None}
    if id(obj) in seen:
        return "<cycle>"
    seen = seen | {id(obj)}
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return {"__class__": type(obj).__name__,
                **{f.name: plain(getattr(obj, f.name), seen) for f in dataclasses.fields(obj)}}
    if hasattr(obj, "model_dump"):          # pydantic v2
        return {"__class__": type(obj).__name__, **plain(obj.model_dump(), seen)}
    if isinstance(obj, dict):
        return {str(plain(k, seen)): plain(v, seen) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [plain(x, seen) for x in obj]
    if isinstance(obj, (set, frozenset)):
        return sorted((plain(x, seen) for x in obj), key=lambda v: json.dumps(v, sort_keys=True))
    if hasattr(obj, "__dict__"):
        return {"__class__": type(obj).__name__, **{k: plain(v, seen) for k, v in vars(obj).items()}}
    return _str(repr(obj))


def save(name, obj):
    with gzip.open(os.path.join(run_dir, name), "wt") as fd:
        json.dump(plain(obj), fd, sort_keys=True, indent=0)


import quchemreport.execution_engine.engine as engine  # noqa: E402
from quchemreport.config.YAML_loader import load_yaml_config  # noqa: E402

_compute, _report = engine.compute_data, engine.generate_report


def compute_data(list_data_models, validated_data, config, compute_flags):
    save("logdata.json.gz", list_data_models)
    out = _compute(list_data_models, validated_data, config, compute_flags)
    save("computed_compute.json.gz", out)
    return out


def generate_report(computed_data, config, *args, **kwargs):
    save("computed_final.json.gz", computed_data)
    return _report(computed_data, config, *args, **kwargs)


engine.compute_data, engine.generate_report = compute_data, generate_report

# POV-Ray pictures change from run to run (random soft light and radiosity); the scene files
# given to POV-Ray do not, so they are the strict check of the POV-Ray path. povray.save deletes
# them after rendering: a copy is kept in RUN_DIR/pov_scenes.
from quchemreport.visualization_engine import povray  # noqa: E402
_render = povray.render


def render(pov_path, png_path, *args, **kwargs):
    import shutil
    os.makedirs(os.path.join(run_dir, "pov_scenes"), exist_ok=True)
    shutil.copy(pov_path, os.path.join(run_dir, "pov_scenes", os.path.basename(pov_path)))
    return _render(pov_path, png_path, *args, **kwargs)


povray.render = render

info = {"host": socket.gethostname(), "config": config_path, "repo": repo,
        "threads": {k: os.environ.get(k) for k in
                    ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                     "SLURM_CPUS_PER_TASK", "SLURM_JOB_ID")}}
t0, c0 = time.time(), time.process_time()
status = 0
try:
    config = load_yaml_config(config_path)
    config.output.output_path = os.path.join(run_dir, "output")
    info["nproc"] = config.resources.nproc
    engine.run(config)
except SystemExit as e:
    status = e.code if isinstance(e.code, int) else 1
except Exception as e:  # same behaviour as cli.py, with the traceback
    import traceback
    traceback.print_exc()
    status = 1
info.update(status=status, wall_s=round(time.time() - t0, 1),
            cpu_s_self=round(time.process_time() - c0, 1),
            maxrss_self_MB=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
            maxrss_children_MB=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024, 1))
with open(os.path.join(run_dir, "run_info.json"), "w") as fd:
    json.dump(info, fd, indent=1)
print("run_info:", json.dumps(info))
sys.exit(status)
