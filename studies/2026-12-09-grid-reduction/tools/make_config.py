"""YAML of one run of the grid-reduction study: case, reduction k (the same k for the "smooth" and
the "sensitive" pictures), pictures of a user's report (1200 px, the default).

usage: python make_config.py CHECKOUT CASE K RUN_DIR
CASE: h2co (tests/data, every section, NTO on), camphor (snapshot case camphor_g09, NTO on),
      azulene (validation/azulene_complet/report_template.yaml, NTO on), helicene6
      (validation/calculs_20261127/selection/rapports/helicene.yaml, NTO on, 3 first states).
"""
import copy
import os
import shutil
import sys

checkout, case, k, run_dir = sys.argv[1], sys.argv[2], int(sys.argv[3]), os.path.abspath(sys.argv[4])
sys.path.insert(0, checkout)
import yaml  # noqa: E402

REPO = "/home/mcadmin/quchemreport_qmckl_20261119"
os.makedirs(run_dir, exist_ok=True)


def copy_logs(cfg):
    """tests.datafiles.log() uncompresses in a folder removed at exit: keep a copy in the run."""
    for entry in cfg["logfiles"]:
        if entry["path"].startswith("/tmp/"):
            target = os.path.join(run_dir, "logs", os.path.basename(os.path.dirname(entry["path"])),
                                  os.path.basename(entry["path"]))
            os.makedirs(os.path.dirname(target), exist_ok=True)
            shutil.copyfile(entry["path"], target)
            entry["path"] = target


if case in ("h2co", "camphor"):
    from tests import snapshot  # noqa: E402
    if case == "h2co":
        from tests.helpers import report_config  # noqa: E402
        entries = [{"path": p, "type": t, **({"reference": True} if i == 0 else {}),
                    **({"excited_state_number": 1} if t == "opt_es" else {})}
                   for i, (p, t) in enumerate(snapshot.H2CO_G09)]
        cfg = report_config(entries, "gaussian", **copy.deepcopy(snapshot.ALL_SECTIONS))
    else:
        cfg = snapshot.case_config("camphor_g09")
    copy_logs(cfg)
else:
    src = {"azulene": f"{REPO}/validation/azulene_complet/report_template.yaml",
           "helicene6": f"{REPO}/validation/calculs_20261127/selection/rapports/helicene.yaml"}[case]
    cfg = yaml.safe_load(open(src))
    cfg["output"].pop("format", None)
    if case == "helicene6":
        cfg["output"]["include"]["excited_states"]["selection"] = {"mode": "first_n", "first_n": 3}

out = cfg["output"]
out["include"]["excited_states"]["natural_transition_orbitals"] = {"enabled": True}
out["image_size"] = 1200
out["image_grid_reduction"] = k
out["image_grid_reduction_sensitive"] = k
out["output_path"] = os.path.join(run_dir, "output")
out["molecule_designated_name"] = f"{case}_k{k}"
out["if_exists"] = "overwrite"
out["export_json"] = False
cfg.setdefault("resources", {})["nproc"] = 8
cfg.setdefault("logging", {})["level"] = "debug"
with open(os.path.join(run_dir, "report.yaml"), "w") as fd:
    yaml.safe_dump(cfg, fd, sort_keys=False)
