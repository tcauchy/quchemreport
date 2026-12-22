"""Gaussian MOs whose largest |c| is tied (within 1e-5, the print precision) with a coefficient of opposite sign:
the sign convention cannot be decided from the printed numbers, and rounding noise could flip it between two runs.

Run from the root of a checkout: PYTHONPATH=/applis/cclib/lib/python3.12/site-packages /applis/conda_envs/quchemreport/bin/python studies/2026-12-21-orbital-phases/ties.py
"""
import os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps
for path in ["gaussian/h2co/OPT.log", "gaussian/acetone/OPT.log", "gaussian/camphor/OPT.log", "gaussian/hcfclbr/OPT.log",
             "gaussian/o2/OPT.log"]:
    s = read_steps(path, "gaussian")[0]
    for spin, C in enumerate(s.results.wavefunction.MO_coefs):
        C = np.asarray(C, float)
        homo = s.results.wavefunction.homo_indexes[spin]
        ties = []
        for k, row in enumerate(C):
            m = np.abs(row).max()
            if row.max() >= m - 1e-5 and -row.min() >= m - 1e-5:
                ties.append(k - homo)
        print(f"{path} spin {spin}: {len(C)} MOs, {len(ties)} tied, offsets from HOMO {ties}")
