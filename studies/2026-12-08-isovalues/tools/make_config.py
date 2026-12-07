"""YAML of one measurement case (run on the compute node: tests.datafiles uncompresses the logs
of the frozen code's tests/data into a local temporary folder).

imported by measure_run.py (case name instead of a YAML file)
"""
import os
import sys

import yaml

ROOT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "code")
sys.path.insert(0, ROOT)
from tests.helpers import report_config  # noqa: E402
from tests.snapshot import CASES, H2CO_G09  # noqa: E402

AZ = "<folder of the azulene logs>/"  # logs not distributed (README.md)
# every picture with iso-surfaces; MEP off (fixed 0.001 density surface, not concerned); NTO on;
# full grid for the pictures is not needed: the measure takes the data before the reduction
OPTIONS = {"output.include.wavefunction.MEP_maps": False,
           "output.include.reactivity.CDFT_indices": True,
           "output.include.reactivity.fukui_functions": True,
           "output.include.excited_states.natural_transition_orbitals.enabled": True,
           "output.include.excited_states.selection.mode": "relevant",
           "output.include.optimized_excited_states.transitions": True,
           "output.include.optimized_excited_states.electron_density_difference": True}

LOGS = {
    "h2co_g09": ("gaussian", H2CO_G09),
    "hcfclbr_g09": ("gaussian", CASES["hcfclbr_g09"][1]),
    "o2_g09": ("gaussian", CASES["o2_g09"][1]),
    "camphor_g09": ("gaussian", CASES["camphor_g09"][1]),
    "camphor_orca": ("orca", CASES["camphor_orca"][1]),
    "acetone_orca": ("orca", CASES["acetone_orca"][1]),
    "biphenyl_g09": ("gaussian", [("gaussian/biphenyl/OPT.log", ["opt", "freq"]),
                                  ("gaussian/biphenyl/TD.log", "td")]),
    "azulene_g09": ("gaussian", [(AZ + "OPT.log", "opt"), (AZ + "FREQ.log", "freq"), (AZ + "TD.log", "td"),
                                 (AZ + "TD_T.log", "td"), (AZ + "SPplus.log", "sp"), (AZ + "SPminus.log", "sp")]),
}
# new calculations of the study (tools/run_g09.slurm): opt + freq in one log (two Link1 steps)
NEW = "/home/mcadmin/etude_isovaleurs_20261207/new_calculations/"
for mol in ("ferrocene", "pushpull_n1", "pushpull_n2", "pushpull_n3", "pushpull_n4", "pushpull_n6", "pushpull_n8"):
    LOGS[mol] = ("gaussian", [(NEW + mol + "/OPT.log", ["opt", "freq"]), (NEW + mol + "/TD.log", "td"),
                              (NEW + mol + "/SPplus.log", "sp"), (NEW + mol + "/SPminus.log", "sp")])


def build(case):
    """YAML configuration (dict) of a case; the logs of tests/data are uncompressed in a temporary
    folder removed when this process ends, so call it in the process that runs the report."""
    solver, logs = LOGS[case]
    entries = []
    for i, (path, kind) in enumerate(logs):
        entry = {"path": path, "type": kind}
        if i == 0:
            entry["reference"] = True
        if kind == "opt_es":
            entry["excited_state_number"] = 1
        entries.append(entry)
    cfg = report_config(entries, solver=solver, **OPTIONS)
    cfg["output"]["molecule_designated_name"] = case
    cfg["output"]["if_exists"] = "overwrite"
    cfg["resources"]["nproc"] = 4
    return cfg
