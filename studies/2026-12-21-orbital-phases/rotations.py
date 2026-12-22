"""For every pair of logs of the same state (studies/2026-12-21-same-state-scf/pairs.txt, |dE| <= 1e-4 hartree) where both
have MO coefficients: which orbitals are rotated between the two SCFs (|cos| < 0.999 of the coefficient vectors, the
sign aside), against the gap of each orbital to its nearest neighbour in energy (hartree); the [calibration] of
DEGENERATE_ORBITAL_GAP (README).

Run from the root of a checkout, in the environment of the tests (tests/run_tests.sh):
    PYTHONPATH=/applis/cclib/lib/python3.12/site-packages /applis/conda_envs/quchemreport/bin/python \
        studies/2026-12-21-orbital-phases/rotations.py > studies/2026-12-21-orbital-phases/rotations.txt
"""
import os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps
EV = 27.211386245988
cache = {}
def step(name):
    rel, k = name.rsplit("#", 1)
    if rel not in cache:
        cache[rel] = read_steps(rel, "orca" if rel.startswith("orca") else "gaussian")
    return cache[rel][int(k) - 1]
rot, flat = [], []
npairs = 0
for line in open("studies/2026-12-21-same-state-scf/pairs.txt"):
    f = line.split()
    if float(f[0]) > 1e-4:
        continue
    a, b = step(f[1]), step(f[2])
    wa, wb = a.results.wavefunction, b.results.wavefunction
    if not wa.MO_coefs or not wb.MO_coefs or len(wa.MO_coefs) != len(wb.MO_coefs):
        continue
    npairs += 1
    for spin in range(len(wa.MO_coefs)):
        A, B = np.asarray(wa.MO_coefs[spin], float), np.asarray(wb.MO_coefs[spin], float)
        if A.shape != B.shape:
            continue
        e = np.asarray(wa.MO_energies[spin], float) / EV
        for k in range(min(len(A), len(e))):
            cos = abs(A[k] @ B[k]) / np.linalg.norm(A[k]) / np.linalg.norm(B[k])
            gap = min([abs(e[k] - e[j]) for j in (k - 1, k + 1) if 0 <= j < min(len(A), len(e))])
            (rot if cos < 0.999 else flat).append((gap, cos, f[1], f[2], spin, k + 1))
print("pairs with orbitals on both sides:", npairs)
print("rotated orbitals:", len(rot), "not rotated:", len(flat))
print("largest gap of a rotated orbital:", max(r[0] for r in rot) if rot else None)
# Every rotated row, and their count per program: the first 15 rows alone hid the 18 Gaussian ones (all at a gap of 0,
# after the ORCA rows of larger gap), which this study first reported as none (Codex review of 5ac4272..e7f01e4, N1)
programs = sorted({r[2].split("/")[0] for r in rot})
print("rotated orbitals per program:", ", ".join(f"{p} {sum(r[2].startswith(p + '/') for r in rot)}" for p in programs))
for r in sorted(rot, reverse=True):
    print(f"  rotated gap {r[0]:.1e} |cos| {r[1]:.4f} {r[2]} {r[3]} spin {r[4]} MO {r[5]}")
small = sorted([r for r in flat], key=lambda r: r[0])[:15]
print("smallest gaps of orbitals not rotated:")
for r in small:
    print(f"  kept gap {r[0]:.1e} |cos| {r[1]:.5f} {r[2]} {r[3]} spin {r[4]} MO {r[5]}")
for t in (1e-5, 2e-5, 5e-5, 1e-4, 2e-4, 5e-4, 1e-3):
    print(f"gap <= {t:.0e}: rotated {sum(r[0] <= t for r in rot)}, not rotated {sum(r[0] <= t for r in flat)}")
