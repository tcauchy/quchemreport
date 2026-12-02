"""Run one report as cli.py does, and save what a snapshot test compares.

usage: python tests/snapshot_run.py CONFIG.yaml RUN_DIR [DATA_DIR]

Started by tests/snapshot.py in a subprocess (Mayavi state and sys.exit stay isolated). The
report is written in RUN_DIR/output (output.output_path is replaced). The package is not
modified: engine.compute_data and povray.render are wrapped from here. Saved in RUN_DIR:

- values.json.gz: the LogData of every step read and the ComputedData passed to the
  pictures and the report, as sorted JSON (see ``plain``);
- pov_scenes/: the POV-Ray scene files, which povray.save deletes after rendering. POV-Ray
  pictures change from run to run (random soft light and radiosity; measured on 28/11/2026,
  validation/revue_complete_20261128/references/README.md); the scenes do not, so they are
  what the test compares for the POV-Ray path;
- env.json: the versions the values depend on (tests/snapshot.py compares them first).

Why a subprocess wrapper rather than a hook in engine.run: the snapshot must check the code as
users run it, without any test-only branch in the package.
"""
import dataclasses
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys

config_path = os.path.abspath(sys.argv[1])
run_dir = os.path.abspath(sys.argv[2])
data_dir = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else None
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.makedirs(run_dir, exist_ok=True)

import numpy as np  # noqa: E402

# Arrays up to this size are written value by value, bigger ones (grids, MO coefficients of
# the larger cases) as a summary with the sha256 of their bytes: the sha256 detects any change
# (the tolerance is 0, results being bit-identical from run to run and node to node, measured
# on 28/11/2026), the sum and extrema say how big a change is. Keeps a reference near 100 kB.
MAX_FULL = 1000
TMP_RE = re.compile(r"/tmp/(tmp|quchemreport_tests_)[A-Za-z0-9_]+")


def _float(x):
    x = float(x)
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    return x


def _str(s):
    """Paths that change from run to run replaced by fixed names."""
    if data_dir:
        s = s.replace(data_dir, "<DATA>")
    s = s.replace(run_dir, "<RUN>")
    s = TMP_RE.sub("<TMP>", s)
    return re.sub(r" at 0x[0-9a-f]+", " at 0x?", s)


def plain(obj, seen=frozenset()):
    """JSON-able copy of obj: floats in full (repr), dataclasses and pydantic models as dicts
    with their class name, arrays as described at MAX_FULL."""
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
            return {"ndarray": list(obj.shape), "dtype": str(obj.dtype), "values": plain(obj.tolist(), seen)}
        a = np.ascontiguousarray(obj)
        num = a.astype(float) if a.dtype.kind in "biuf" else None
        return {"ndarray": list(a.shape), "dtype": str(a.dtype),
                "sha256": hashlib.sha256(a.tobytes()).hexdigest(),
                **({"sum": _float(num.sum()), "abs_sum": _float(np.abs(num).sum()),
                    "min": _float(num.min()), "max": _float(num.max())} if num is not None else {})}
    if id(obj) in seen:
        return "<cycle>"
    seen = seen | {id(obj)}
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return {"__class__": type(obj).__name__,
                **{f.name: plain(getattr(obj, f.name), seen) for f in dataclasses.fields(obj)}}
    if hasattr(obj, "model_dump"):          # pydantic v2 models (LogData)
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


def environment():
    """Versions the results depend on. cclib is identified by a hash of its source files,
    since the lab installs patched versions (see docs/roadmap.md) under the same version
    number."""
    import importlib
    import importlib.metadata
    import platform
    env = {"python": platform.python_version()}
    for name in ("numpy", "scipy", "qmckl", "vtk", "mayavi", "rdkit", "matplotlib",
                 "PIL", "pylatex", "pydantic", "cclib"):
        try:
            mod = importlib.import_module(name)
            version = getattr(mod, "__version__", getattr(mod, "VERSION", None))
            env[name] = str(version or importlib.metadata.version(name))
        except Exception as error:  # an optional module missing is part of the environment
            env[name] = f"not importable ({type(error).__name__})"
    # The QMCkl and TREXIO C libraries are built by hand in /applis (no version in the Python
    # module): identified by the sha256 of the files the qmckl extension loads.
    try:
        import qmckl
        so = [os.path.join(os.path.dirname(qmckl.__file__), f) for f in os.listdir(os.path.dirname(qmckl.__file__))
              if f.startswith("_qmckl") and f.endswith(".so")][0]
        ldd = subprocess.run(["ldd", so], capture_output=True, text=True).stdout
        for line in ldd.splitlines():
            if "libqmckl" in line or "libtrexio" in line:
                lib = os.path.realpath(line.split("=>")[1].split("(")[0].strip())
                with open(lib, "rb") as fd:
                    env[os.path.basename(lib).split(".")[0] + "_sha256"] = hashlib.sha256(fd.read()).hexdigest()
    except Exception as error:
        env["qmckl_libraries"] = f"not identified ({type(error).__name__})"
    import cclib
    digest = hashlib.sha256()
    base = os.path.dirname(cclib.__file__)
    for d, _, files in sorted(os.walk(base)):
        for f in sorted(files):
            if f.endswith(".py"):
                digest.update(os.path.relpath(os.path.join(d, f), base).encode())
                with open(os.path.join(d, f), "rb") as fd:
                    digest.update(fd.read())
    env["cclib_sources_sha256"] = digest.hexdigest()
    try:
        env["blas"] = [lib["name"] + " " + lib.get("version", "")
                       for lib in np.show_config(mode="dicts")["Build Dependencies"].values()
                       if isinstance(lib, dict) and "name" in lib]
    except Exception:
        env["blas"] = "unknown"
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[var] = os.environ.get(var)
    return env


import quchemreport.execution_engine.engine as engine  # noqa: E402
from quchemreport.config.YAML_loader import load_yaml_config  # noqa: E402
from quchemreport.visualization_engine import povray  # noqa: E402

_compute, _report, _render = engine.compute_data, engine.generate_report, povray.render
_values = {}


def compute_data(list_data_models, validated_data, config, compute_flags, settings):
    _values["logdata"] = plain(list_data_models)
    return _compute(list_data_models, validated_data, config, compute_flags, settings)


def generate_report(computed_data, config, *args, **kwargs):
    # after the pictures, which may add to the computed data (measured equal for acetone)
    _values["computed_data"] = plain(computed_data)
    with gzip.open(os.path.join(run_dir, "values.json.gz"), "wt") as fd:
        json.dump(_values, fd, sort_keys=True, indent=0)
    return _report(computed_data, config, *args, **kwargs)


def render(pov_path, png_path, *args, **kwargs):
    os.makedirs(os.path.join(run_dir, "pov_scenes"), exist_ok=True)
    shutil.copy(pov_path, os.path.join(run_dir, "pov_scenes", os.path.basename(pov_path)))
    return _render(pov_path, png_path, *args, **kwargs)


engine.compute_data, engine.generate_report, povray.render = compute_data, generate_report, render

with open(os.path.join(run_dir, "env.json"), "w") as fd:
    json.dump(environment(), fd, indent=1, sort_keys=True)
config = load_yaml_config(config_path)
config.output.output_path = os.path.join(run_dir, "output")
engine.run(config)
