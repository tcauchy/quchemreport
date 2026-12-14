"""Summary of compare_cut.py (results/*.jsonl): per case and overall, median / max of the relative L2 error
of the transition density (rhoT) and of the density difference (EDD), |dLambda| and |d d_CT| (pm), for the
truncation to 0.001 (IOp(9/40=3)) and to 0.1 (default), against the IOp(9/40=4) log. States whose rhoT is
below 5 % of the largest of the log (forbidden by symmetry) are counted apart: their relative error is noise."""
import glob
import json
import os
import sys

import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(line) for f in sorted(glob.glob(os.path.join(D, "..", "results", "*.jsonl"))) for line in open(f)]


def stats(values):
    v = [x for x in values if x is not None]
    return f"{np.median(v):.4f} / {max(v):.4f} (n={len(v)})" if v else "-"


def summary(label, sel):
    print(f"\n## {label}: {len(sel)} states")
    for cut in ("cut3", "cut1"):
        print(f"  {cut}: rhoT {stats([r.get(cut + '_rhoT_rel_l2') for r in sel])}; "
              f"EDD {stats([r.get(cut + '_edd_rel_l2') for r in sel])}; "
              f"|dLambda| {stats([abs(r[cut + '_lambda'] - r['lambda_all']) if r.get(cut + '_lambda') is not None else None for r in sel])}; "
              f"|d dCT| pm {stats([abs(r[cut + '_dct_pm'] - r['dct_all_pm']) if r.get(cut + '_dct_pm') is not None else None for r in sel])}; "
              f"1 - norm {stats([1 - r[cut + '_norm'] for r in sel])}")


allowed = [r for r in rows if (r.get("rhoT_max_over_log") or 0) >= 0.05]
forbidden = [r for r in rows if (r.get("rhoT_max_over_log") or 0) < 0.05]
for case in sorted({r["case"] for r in rows}):
    summary(case, [r for r in allowed if r["case"] == case])
summary("ALL (rhoT >= 5 % of the log maximum)", allowed)
summary("forbidden-like states (rhoT < 5 %)", forbidden)
print("\nWorst 10 states for cut3 (rhoT):")
for r in sorted(allowed, key=lambda r: -(r.get("cut3_rhoT_rel_l2") or 0))[:10]:
    print(f"  {r['case']} S{r['state']} {r['sym']}: cut3 {r.get('cut3_rhoT_rel_l2'):.4f} "
          f"(kept X {r['cut3_n_x']}/{r['n_x']}, Y {r['cut3_n_y']}/{r['n_y']}), cut1 {r.get('cut1_rhoT_rel_l2'):.4f}, "
          f"smallest printed {r['smallest_printed']:.5f}")
