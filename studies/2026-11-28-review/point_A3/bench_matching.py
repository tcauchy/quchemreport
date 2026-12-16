"""A3 commit 1: the fast matching (atom_order.best_match) against the enumeration of 0dda859.
(1) each geometry of tests/data/geometries renumbered at random, rotated and translated: numbering found, RMSD, time;
(2) distance to the mirror image (chirality) compared with measure_chirality.txt (enumeration, capped at 100000).
usage (repository root): python bench_matching.py"""
import glob, time
import numpy as np
from rdkit import Chem
from quchemreport.utility_services.atom_order import best_match

pt = Chem.GetPeriodicTable(); rng = np.random.default_rng(6)
print(f"{'geometry':16s} {'atoms':>5s} {'renumbered: RMSD':>17s} {'time':>6s} {'mirror distance':>16s} {'time':>6s}")
for f in sorted(glob.glob("tests/data/geometries/*.xyz")):
    lines = open(f).read().split("\n"); n = int(lines[0]); rows = [l.split() for l in lines[2:2 + n]]
    z = [pt.GetAtomicNumber(r[0]) for r in rows]; x = np.array([[float(v) for v in r[1:4]] for r in rows])
    order = rng.permutation(n); q, _ = np.linalg.qr(rng.normal(size=(3, 3))); q *= np.sign(np.linalg.det(q))
    y = (x[order] @ q.T) + rng.normal(size=3)
    t = time.time(); perm, r1 = best_match(z, x, [z[i] for i in order], y); t1 = time.time() - t
    ok = perm is not None and np.allclose([z[order[p]] for p in perm], z)
    t = time.time(); _, r2 = best_match(z, x, z, x * [1, 1, -1], tol=0.0); t2 = time.time() - t
    print(f"{f.split('/')[-1][:-4]:16s} {n:5d} {r1:12.1e} {'ok' if ok else 'NO':>4s} {t1:6.2f} {r2:16.2e} {t2:6.2f}", flush=True)
