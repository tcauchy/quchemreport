"""Gaps between consecutive orbital energies (hartree) in the logs of tests/data with MO coefficients: the smallest gaps,
to separate degenerate orbitals (equal to the printed precision) from close but distinct ones (README, [calibration]).

Run from the root of a checkout, in the environment of the tests (tests/run_tests.sh):
    PYTHONPATH=/applis/cclib/lib/python3.12/site-packages /applis/conda_envs/quchemreport/bin/python \\
        studies/2026-12-21-orbital-phases/gaps.py > studies/2026-12-21-orbital-phases/gaps.txt
"""
import glob, os, sys, io, contextlib, logging
import numpy as np
sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps
rows = []
for path in sorted(glob.glob("tests/data/**/*.log.gz", recursive=True) + glob.glob("tests/data/**/*.out.gz", recursive=True)):
    rel = os.path.relpath(path, "tests/data")[:-3]
    solver = "gaussian" if rel.startswith("gaussian") else "orca"
    try:
        steps = read_steps(rel, solver)
    except Exception as e:
        continue
    for k, m in enumerate(steps):
        wf = m.results.wavefunction
        if not wf.MO_coefs or not wf.MO_energies:
            continue
        for spin, e in enumerate(wf.MO_energies):
            e = np.asarray(e, float)   # cclib: eV
            e = e[np.isfinite(e)]
            gaps = np.diff(np.sort(e))
            for i, g in enumerate(gaps):
                rows.append((g, rel, k, spin, i))
rows.sort()
EV = 27.211386245988
print("n gaps", len(rows))
import collections
hist = collections.Counter()
for g, *_ in rows:
    gh = g / EV
    b = "0" if gh == 0 else f"1e{int(np.floor(np.log10(gh)))}"
    hist[b] += 1
for b in sorted(hist, key=lambda s: -1e99 if s == "0" else float(s)):
    print("gap (hartree) bin", b, hist[b])
print("smallest nonzero gaps above 1e-6 hartree:")
for g, rel, k, spin, i in [r for r in rows if r[0] / EV > 1e-6][:25]:
    print(f"  {g / EV:.2e} Eh  {rel} step {k} spin {spin} orbitals {i + 1}/{i + 2}")
print("largest gaps below 1e-5 hartree:")
for g, rel, k, spin, i in [r for r in rows if r[0] / EV <= 1e-5][-10:]:
    print(f"  {g / EV:.2e} Eh  {rel} step {k} spin {spin} orbitals {i + 1}/{i + 2}")
print("fine histogram of the gaps below 1e-3 hartree:")
edges = [0, 1.5e-5, 2.5e-5, 5e-5, 1e-4, 2e-4, 5e-4, 1e-3]
gh = np.array([r[0] / EV for r in rows])
for a, b in zip(edges[:-1], edges[1:]):
    print(f"  [{a:.1e}, {b:.1e}): {int(((gh >= a) & (gh < b)).sum())}")
print("gaps from 1.5e-5 to 1e-3 hartree:")
for g, rel, k, spin, i in rows:
    if 1.5e-5 <= g / EV < 1e-3:
        print(f"  {g / EV:.2e} Eh  {rel} step {k} spin {spin} orbitals {i + 1}/{i + 2}")
