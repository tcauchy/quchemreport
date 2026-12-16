"""Run one snapshot case exactly as tests/snapshot.py does, and also save every large array of
the ComputedData (more than snapshot_run.MAX_FULL elements, which values.json.gz keeps only as a
sha256 and summaries) in arrays.npz, keyed by the same path as in values.json.gz.

Diagnostic tool for the Debian 13 / cluster comparison (10/12/2026); not part of the package.

usage: python dump_case_arrays.py QUCHEMREPORT_CHECKOUT CASE OUT_DIR [PATH_REGEX]
       (PATH_REGEX: keep only the arrays whose path matches it, re.search; default all)
       (OUT_DIR gets report.yaml, values.json.gz, env.json, output/, arrays.npz, arrays_index.json)
"""
import dataclasses
import json
import os
import re
import runpy
import sys

root, case, out = os.path.abspath(sys.argv[1]), sys.argv[2], os.path.abspath(sys.argv[3])
keep = sys.argv[4] if len(sys.argv) > 4 else ""
sys.path.insert(0, root)
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from tests import snapshot  # noqa: E402

MAX_FULL = 1000


def walk(obj, path, found, seen=frozenset()):
    if isinstance(obj, np.ndarray):
        if obj.dtype != object and obj.size > MAX_FULL:
            found[path] = np.ascontiguousarray(obj)
        elif obj.dtype == object:
            for i, x in enumerate(obj.tolist()):
                walk(x, f"{path}[{i}]", found, seen)
        return
    if obj is None or isinstance(obj, (bool, int, float, complex, str, bytes, np.generic)) or id(obj) in seen:
        return
    seen = seen | {id(obj)}
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        for f in dataclasses.fields(obj):
            walk(getattr(obj, f.name), f"{path}.{f.name}", found, seen)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            walk(v, f"{path}.{k}", found, seen)
    elif isinstance(obj, (list, tuple)):
        for i, x in enumerate(obj):
            walk(x, f"{path}[{i}]", found, seen)
    elif hasattr(obj, "__dict__") and not isinstance(obj, type):
        for k, v in vars(obj).items():
            walk(v, f"{path}.{k}", found, seen)


os.makedirs(out, exist_ok=True)
cfg = snapshot.case_config(case)
config_path = os.path.join(out, "report.yaml")
with open(config_path, "w") as fd:
    yaml.safe_dump(cfg, fd, sort_keys=False)
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = str(snapshot.THREADS)   # as snapshot.run_case (set before numpy loads BLAS
                                            # would be stricter: run with these variables exported)
data_dir = os.path.dirname(os.path.dirname(os.path.dirname(cfg["logfiles"][0]["path"])))

import quchemreport.execution_engine.engine as engine  # noqa: E402
_report = engine.generate_report


def generate_report(computed_data, config, *args, **kwargs):
    found = {}
    walk(computed_data, "", found)
    found = {k: a for k, a in found.items() if re.search(keep, k)}
    np.savez_compressed(os.path.join(out, "arrays.npz"), **found)
    with open(os.path.join(out, "arrays_index.json"), "w") as fd:
        json.dump({k: {"shape": list(a.shape), "dtype": str(a.dtype)} for k, a in found.items()}, fd, indent=1)
    return _report(computed_data, config, *args, **kwargs)


engine.generate_report = generate_report     # wrapped again by snapshot_run, which reads it at import
sys.argv = [os.path.join(root, "tests", "snapshot_run.py"), config_path, out, data_dir]
runpy.run_path(sys.argv[0], run_name="__main__")
