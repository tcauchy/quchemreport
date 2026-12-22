"""Lambda of the ORCA TD logs of tests/data with their own orbitals, and with those of their optimization (orbitals of
the TD removed in memory, as a TD printed without Print[ P_MOs ]): the effect of the orbitals that rotate between the two
SCFs (rotations.txt). Run as rotations.py, under xvfb-run (tests.test_td_orbitals). The column of a state left out by
DEGENERATE_ORBITAL_GAP is nan: run on the commit before the [calibration] to see the Lambda it leaves out. Runs on the
branch archive/phase-borrowing-20261222 only (a8b4993 there): the strict rule of 22/12/2026 borrows no Lambda.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from tests.test_td_orbitals import excited
for o, lender, td in [("orca6/o2/", "OPT_FREQ.out", "TD.out"), ("orca6/camphor/", "OPT_FREQ.out", "TD.out"),
                      ("orca7/acetone/", "OPT_FREQ.out", "TD.out"), ("orca6/h2co/", "OPT_FREQ.out", "TD.out"),
                      ("orca6/hcfclbr/", "OPT_FREQ.out", "TD.out")]:
    def masked(models):
        models[1].results.wavefunction.MO_coefs = []
    own, _ = excited([(o + lender, "opt"), (o + td, "td")], "orca")
    lent, _ = excited([(o + lender, "opt"), (o + td, "td")], "orca", change=masked)
    a = np.array([np.nan if v is None else v for v in own.derived.excited_states.Tozer_lambda[1]])
    b = np.array([np.nan if v is None else v for v in lent.derived.excited_states.Tozer_lambda[1]])
    d = np.abs(a - b)
    print(o + td, "states", len(a), "max |dLambda|", np.nanmax(d), "per state", np.round(d, 4).tolist())
