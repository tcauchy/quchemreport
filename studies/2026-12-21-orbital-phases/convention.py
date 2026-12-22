"""Does Gaussian fix the sign of each MO by a convention? For each log: share of MOs whose largest-|c| coefficient is
positive, and share whose sum of coefficients is positive.

Run from the root of a checkout: PYTHONPATH=/applis/cclib/lib/python3.12/site-packages /applis/conda_envs/quchemreport/bin/python studies/2026-12-21-orbital-phases/convention.py
"""
import os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps
for path, solver in [("gaussian/h2co/OPT.log", "gaussian"), ("gaussian/h2co/TD_full.log", "gaussian"),
                     ("gaussian/acetone/OPT.log", "gaussian"), ("gaussian/camphor/TD.log", "gaussian"),
                     ("gaussian/hcfclbr/TD_permuted.log", "gaussian"), ("orca7/acetone/TD.out", "orca")]:
    s = read_steps(path, solver)[0]
    C = np.asarray(s.results.wavefunction.MO_coefs[0], float)
    big = np.array([row[np.argmax(np.abs(row))] > 0 for row in C])
    tot = np.array([row.sum() > 0 for row in C])
    print(f"{path}: {len(C)} MOs, largest coefficient positive {big.mean():.2f}, sum positive {tot.mean():.2f}")
