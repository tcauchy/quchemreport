"""Summary of compare_nto.py (results/nto/*.jsonl): per truncation, |d weight| of pair 1 and the overlaps of
its hole and electron with the reference (IOp(9/40=4)), median / min or max, per case and overall."""
import glob
import json
import os

import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(line) for f in sorted(glob.glob(os.path.join(D, "..", "results", "nto", "*.jsonl"))) for line in open(f)]


def med(v, worst):
    v = [x for x in v if x is not None]
    return f"{np.median(v):.4f} / {worst(v):.4f}" if v else "-"


def summary(label, sel):
    print(f"\n## {label}: {len(sel)} states")
    for cut in ("cut3", "cut1"):
        dw = [abs(r[cut + "_weights"][0] - r["ref_weights"][0]) if r.get(cut + "_weights") and r["ref_weights"]
              else None for r in sel]
        print(f"  {cut}: |d w1| median/max {med(dw, max)}; hole overlap median/min "
              f"{med([r.get(cut + '_hole_overlap') for r in sel], min)}; electron overlap median/min "
              f"{med([r.get(cut + '_electron_overlap') for r in sel], min)}; spin changed "
              f"{sum(1 for r in sel if r.get(cut + '_same_spin') is False)}")


for case in sorted({r["case"] for r in rows}):
    summary(case, [r for r in rows if r["case"] == case])
summary("ALL", rows)
print("\nStates with an overlap < 0.99 at cut3 (pair 1; a degenerate pair can rotate):")
for r in rows:
    h, e = r.get("cut3_hole_overlap"), r.get("cut3_electron_overlap")
    if h is not None and min(h, e) < 0.99:
        print(f"  {r['case']} S{r['state']} {r['sym']}: hole {h:.4f} electron {e:.4f}, w ref {r['ref_weights']} "
              f"cut3 {r['cut3_weights']}")
