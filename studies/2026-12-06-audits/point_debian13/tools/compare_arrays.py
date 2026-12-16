"""Point-by-point comparison of two arrays.npz dumps (dump_case_arrays.py) of the same case.

usage: python compare_arrays.py A.npz B.npz  -> one line per array: number of differing elements, largest
absolute difference, the same relative to max|A|, and max|A|; arrays only in one dump listed at the end.
"""
import sys
import numpy as np

a, b = (np.load(p, allow_pickle=False) for p in sys.argv[1:3])
ka, kb = set(a.files), set(b.files)
print(f"{'array':95s} {'n_diff':>10s} {'size':>10s} {'max_abs':>10s} {'max_rel':>10s} {'max|A|':>10s}")
for k in sorted(ka & kb):
    x, y = a[k], b[k]
    if x.shape != y.shape:
        print(k, "SHAPE", x.shape, y.shape)
        continue
    if x.dtype.kind not in "fc":
        n = int(np.count_nonzero(x != y))
        print(f"{k:95s} {n:10d} {x.size:10d} (dtype {x.dtype})")
        continue
    d = np.abs(x - y)
    n = int(np.count_nonzero(d))
    scale = float(np.abs(x).max())
    mx = float(d.max())
    print(f"{k:95s} {n:10d} {x.size:10d} {mx:10.3e} {mx / scale if scale else float('nan'):10.3e} {scale:10.3e}")
for k in sorted(ka - kb):
    print("only in A:", k)
for k in sorted(kb - ka):
    print("only in B:", k)
