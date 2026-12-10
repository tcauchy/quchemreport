"""Run one report of the grid-reduction study as cli.py does and save, in RUN_DIR/isovalues.json,
the iso-value of every iso-surface picture (name -> value, mode, share, kind) given to the report,
and the time of the computations and of the pictures.

usage: python run_case.py CHECKOUT report.yaml RUN_DIR
"""
import json
import os
import sys
import time

checkout, config_path, run_dir = sys.argv[1:4]
sys.path.insert(0, checkout)
import quchemreport.execution_engine.engine as engine  # noqa: E402
from quchemreport.config.yaml_loader import load_yaml_config  # noqa: E402

saved = {"time_s": {}}
_compute, _pictures, _report = engine.compute_data, engine.generate_visualization, engine.generate_report


def timed(name, func):
    def wrapper(*args, **kwargs):
        t0 = time.perf_counter()
        out = func(*args, **kwargs)
        saved["time_s"][name] = time.perf_counter() - t0
        return out
    return wrapper


def report(computed_data, config, *args, **kwargs):
    pictures = kwargs["isovalues"].pictures
    saved["isovalues"] = {name: {"value": iso.value, "mode": iso.mode, "share": iso.share, "kind": iso.kind}
                          for name, iso in sorted(pictures.items())}
    return _report(computed_data, config, *args, **kwargs)


engine.compute_data = timed("computations", _compute)
engine.generate_visualization = timed("pictures", _pictures)
engine.generate_report = timed("report", report)
t0 = time.perf_counter()
engine.run(load_yaml_config(config_path), yaml_path=config_path)
saved["time_s"]["total"] = time.perf_counter() - t0
with open(os.path.join(run_dir, "isovalues.json"), "w") as fd:
    json.dump(saved, fd, indent=1)
print("times:", {k: round(v) for k, v in saved["time_s"].items()})
