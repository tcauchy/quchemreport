"""Summary of compare_tda.py (results/*.jsonl): per case and per group (ORCA TDA, Gaussian TDA, Gaussian full
TD-DFT), median / max of the relative L2 errors of the transition density and density difference, |dLambda|,
|d d_CT| (pm), 1 - norm, |d w1| and min overlaps of the NTO pair 1, for the truncations to 0.1, 1e-3 and 1e-4.
States whose transition density is below 5 % of the largest of the log, and states whose two NTO pairs have the
same weight (degenerate), are left out of the rhoT and NTO columns respectively."""
import glob
import json
import os

import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(line) for f in sorted(glob.glob(os.path.join(D, "..", "results", "*.jsonl"))) for line in open(f)]


def st(v, worst=max):
    v = [x for x in v if x is not None]
    return f"{np.median(v):.4f}/{worst(v):.4f}" if v else "-"


def degenerate(r):
    w = r.get("nto_ref_weights") or []
    return len(w) > 1 and abs(w[0] - w[1]) < 1e-3


def summary(label, sel):
    print(f"\n## {label}: {len(sel)} states")
    allowed = [r for r in sel if (r.get("rhoT_max_over_log") or 0) >= 0.05]
    nto = [r for r in sel if not degenerate(r)]
    for cut in ("cut1", "cut3", "cut4"):
        dl = [abs(r[cut + "_lambda"] - r["lambda_all"]) if r.get(cut + "_lambda") is not None and r["lambda_all"] is not None else None for r in sel]
        dd = [abs(r[cut + "_dct_pm"] - r["dct_all_pm"]) if r.get(cut + "_dct_pm") is not None else None for r in sel]
        dw = [abs(r[cut + "_nto_weights"][0] - r["nto_ref_weights"][0]) if r.get(cut + "_nto_weights") and r["nto_ref_weights"] else None for r in nto]
        print(f"  {cut}: rhoT {st([r.get(cut + '_rhoT_rel_l2') for r in allowed])} | EDD {st([r.get(cut + '_edd_rel_l2') for r in sel])}"
              f" | dLambda {st(dl)} | d dCT pm {st(dd)} | 1-norm {st([r['norm_all'] - r[cut + '_norm'] for r in sel])}"
              f" | NTO dw1 {st(dw)} hole {st([r.get(cut + '_hole_overlap') for r in nto], min)}"
              f" elec {st([r.get(cut + '_electron_overlap') for r in nto], min)}")


for case in sorted({r["case"] for r in rows}):
    sel = [r for r in rows if r["case"] == case]
    summary(f"{case} (smallest printed {min(r['smallest_printed'] for r in sel if r['smallest_printed']):.1e})", sel)
groups = {"ORCA 7.0 TDA": lambda r: r["program"] == "orca",
          "Gaussian 09 TDA": lambda r: r["case"].endswith("_tda"),
          "Gaussian 09 full TD-DFT (push-pull n6, ref IOp(9/40=5))": lambda r: r["case"].endswith("_td")}
for label, keep in groups.items():
    summary("GROUP " + label, [r for r in rows if keep(r)])
print("\nWorst 8 states for cut3 and cut4 (rhoT):")
for cut in ("cut3", "cut4"):
    for r in sorted([r for r in rows if (r.get("rhoT_max_over_log") or 0) >= 0.05], key=lambda r: -(r.get(cut + "_rhoT_rel_l2") or 0))[:8]:
        print(f"  {cut} {r['case']} S{r['state']} {r['sym']}: {r.get(cut + '_rhoT_rel_l2'):.4f} (kept X {r[cut + '_n_x']}/{r['n_x']}, Y {r[cut + '_n_y']}/{r['n_y']})")
