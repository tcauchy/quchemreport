"""Write the YAML of a memory run: a snapshot case (tests/snapshot.py) with the NTO pictures on or
off and the grid reductions of a user's report (config.py defaults: 2 and 1).

usage: python make_config.py CHECKOUT CASE on|off RUN_DIR
"""
import os
import sys

checkout, case, nto, run_dir = sys.argv[1:5]
sys.path.insert(0, checkout)
import yaml  # noqa: E402
from tests.snapshot import case_config  # noqa: E402

cfg = case_config(case)
cfg["output"]["include"]["excited_states"]["natural_transition_orbitals"]["enabled"] = nto == "on"
cfg["output"]["image_grid_reduction"] = 2
cfg["output"]["image_grid_reduction_sensitive"] = 1
cfg["output"]["output_path"] = os.path.join(run_dir, "output")
cfg["output"]["molecule_designated_name"] = f"{case}_nto_{nto}"
cfg["output"]["export_json"] = False
os.makedirs(run_dir, exist_ok=True)
# tests.datafiles.log() uncompresses the logs in a folder removed when this script ends: copy them
import shutil  # noqa: E402
for entry in cfg["logfiles"]:
    target = os.path.join(run_dir, "logs", os.path.basename(os.path.dirname(entry["path"])), os.path.basename(entry["path"]))
    os.makedirs(os.path.dirname(target), exist_ok=True)
    shutil.copyfile(entry["path"], target)
    entry["path"] = target
with open(os.path.join(run_dir, "report.yaml"), "w") as fd:
    yaml.safe_dump(cfg, fd, sort_keys=False)
