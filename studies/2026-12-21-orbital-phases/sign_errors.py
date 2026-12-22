"""Orbitals of opposite sign between a TD log and the log that would lend it its orbitals, and the error they make if
the amplitudes of the TD are put on the lent orbitals, in the MO basis: transition density T = X + Y (occupied x virtual;
the global sign of T is free: the smaller of the two), density difference blocks D_occ = X X^T + Y Y^T and
D_virt = X^T X + Y^T Y; relative Frobenius norms. Only the signs: the two logs have the same orbitals up to sign (|cos| of
every pair of coefficient vectors at least 0.999, printed).

Run from the root of a checkout, in the environment of the tests (tests/run_tests.sh):
    PYTHONPATH=/applis/cclib/lib/python3.12/site-packages /applis/conda_envs/quchemreport/bin/python \
        studies/2026-12-21-orbital-phases/sign_errors.py > studies/2026-12-21-orbital-phases/sign_errors.txt
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps  # noqa: E402

PAIRS = [  # (program, lending log, TD log with its own orbitals, the same TD without them)
    ("gaussian", "gaussian/acetone/OPT.log", "gaussian/acetone/TD_noread.log", "gaussian/acetone/TD_noread_noMO.log"),
    ("gaussian", "gaussian/acetone/OPT.log", "gaussian/acetone/TD.log", None),
    ("gaussian", "gaussian/h2co/OPT.log", "gaussian/h2co/TD_full.log", None),
    ("gaussian", "gaussian/h2co/OPT.log", "gaussian/h2co/TD.log", "gaussian/h2co/TD_noMO.log"),
    ("gaussian", "gaussian/camphor/OPT.log", "gaussian/camphor/TD.log", None),
    ("orca", "orca7/acetone/OPT_FREQ.out", "orca7/acetone/TD.out", "orca7/acetone/TD_noMO.out"),
    ("orca", "orca6/h2co/OPT_FREQ.out", "orca6/h2co/TD.out", None),
    ("orca", "orca6/camphor/OPT_FREQ.out", "orca6/camphor/TD.out", None),
    ("orca", "orca6/hcfclbr/OPT_FREQ.out", "orca6/hcfclbr/TD.out", None),
]


def matrix(amplitudes, occ, vir):
    m = np.zeros((len(occ), len(vir)))
    for (i, _), (a, _), c in amplitudes or []:
        if np.isfinite(c):
            m[occ.index(i), vir.index(a)] += c
    return m


for program, lender_path, td_path, twin_path in PAIRS:
    lender, td = read_steps(lender_path, program)[0], read_steps(td_path, program)[0]
    A = np.asarray(lender.results.wavefunction.MO_coefs[0], float)
    B = np.asarray(td.results.wavefunction.MO_coefs[0], float)
    n = min(len(A), len(B))
    cos = np.array([A[k] @ B[k] / np.linalg.norm(A[k]) / np.linalg.norm(B[k]) for k in range(n)])
    sign = np.sign(cos)
    e_l, e_t = lender.results.wavefunction.total_molecular_energy, td.results.wavefunction.total_molecular_energy
    print(f"\n{td_path} on the orbitals of {lender_path}: SCF energies {e_l:.9f} / {e_t:.9f} hartree; {n} MOs, "
          f"{int((cos < -0.999).sum())} of opposite sign {[int(k) for k in np.flatnonzero(cos < -0.999) + 1] if (cos < -0.999).sum() < 12 else ''}, "
          f"{int((abs(cos) < 0.999).sum())} with |cos| < 0.999")
    es = td.results.excited_states
    if twin_path:
        twin = read_steps(twin_path, program)[0].results.excited_states
        same = (twin.et_transitions == es.et_transitions and twin.et_deexcitations == es.et_deexcitations)
        print(f"  amplitudes of {twin_path} (no orbitals) identical to those of {td_path}: {same}")
    deexc = es.et_deexcitations or [[] for _ in es.et_transitions]
    for k, (x_amp, y_amp) in enumerate(zip(es.et_transitions, deexc)):
        occ = sorted({i for (i, _), _, _ in list(x_amp) + list(y_amp)})
        vir = sorted({a for _, (a, _), _ in list(x_amp) + list(y_amp)})
        X, Y = matrix(x_amp, occ, vir), matrix(y_amp, occ, vir)
        so, sv = np.diag(sign[occ]), np.diag(sign[vir])
        T = X + Y
        Tm = so @ T @ sv
        t_err = min(np.linalg.norm(T - Tm), np.linalg.norm(T + Tm)) / np.linalg.norm(T)
        Do, Dv = X @ X.T + Y @ Y.T, X.T @ X + Y.T @ Y
        d_err = np.sqrt(np.linalg.norm(Do - so @ Do @ so) ** 2 + np.linalg.norm(Dv - sv @ Dv @ sv) ** 2) / \
            np.sqrt(np.linalg.norm(Do) ** 2 + np.linalg.norm(Dv) ** 2)
        print(f"  S{k + 1}: |Y| {np.linalg.norm(Y):.4f}; transition density error {t_err:.3f}, density difference error "
              f"{d_err:.3f}")
