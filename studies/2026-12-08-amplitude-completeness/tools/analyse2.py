"""Point 2b, part 2: errors of the pictures from the default-printed amplitudes, by band of
sum X^2 printed (what the completeness warning sees). results/*.jsonl from compare.py."""
import glob, json
import numpy as np
from scipy.stats import spearmanr

rows = [json.loads(l[4:]) for f in sorted(glob.glob("results/*.jsonl")) for l in open(f) if l.startswith("ROW ")]
for r in rows:
    r["tda"] = r["program"] == "orca"
    # transition density error from the X truncation alone (ORCA TDA: no Y at all)
    r["rhoT_X"] = r["rhoT_rel_l2"] if r["tda"] else r.get("rhoT_rel_l2_Xcut_Yall")
    r["zero"] = (r.get("rhoT_max_all_over_log") or 0) < 0.01     # zero or ~zero transition density
print("check x2_all - y2_all (all amplitudes):",
      f"min {min(r['x2_all'] - r['y2_all'] for r in rows):.4f} max {max(r['x2_all'] - r['y2_all'] for r in rows):.4f}")
print(f"{len(rows)} states, {sum(r['zero'] for r in rows)} with a (near) zero transition density left out of rhoT columns\n")
bands = [(0.999, 9, ">= 0.999"), (0.995, 0.999, "0.995-0.999"), (0.99, 0.995, "0.99-0.995"),
         (0.98, 0.99, "0.98-0.99"), (0.95, 0.98, "0.95-0.98"), (0, 0.95, "< 0.95")]
def stats(v):
    v = [x for x in v if x is not None]
    return f"{np.median(v):5.2f} {max(v):5.2f}" if v else "    -     -"
print(f"{'sum X2 printed':15} {'n':>3} | {'EDD med max':>11} | {'rhoT(X cut) med max':>19} | {'rhoT TD-DFT, all cut':>20} | {'|dCT| pm med max':>16}")
for lo, hi, name in bands:
    b = [r for r in rows if lo <= r["x2_printed"] < hi]
    if not b: continue
    dct = [abs(r["dct_printed_pm"] - r["dct_all_pm"]) for r in b if r.get("dct_all_pm") is not None and r["dct_all_pm"] > 5]
    print(f"{name:15} {len(b):3} | {stats([r['edd_rel_l2'] for r in b]):>11} | "
          f"{stats([r['rhoT_X'] for r in b if not r['zero']]):>19} | "
          f"{stats([r['rhoT_rel_l2'] for r in b if not r['zero'] and not r['tda']]):>20} | {stats(dct):>16}")
print()
nz = [r for r in rows if not r["zero"]]
for name, metric in (("1 - sum X2 printed", lambda r: 1 - r["x2_printed"]),
                     ("1 - (X2-Y2) printed", lambda r: 1 - (r["x2_printed"] - (r.get("y2_printed") or 0))),
                     ("missing share (x2_all - x2_printed)/x2_all", lambda r: (r["x2_all"] - r["x2_printed"]) / r["x2_all"])):
    for target in ("edd_rel_l2", "rhoT_X", "rhoT_rel_l2"):
        sub = [r for r in nz if r.get(target) is not None]
        rho, p = spearmanr([metric(r) for r in sub], [r[target] for r in sub])
        print(f"Spearman {name:45} vs {target:12}: {rho:+.2f} (n={len(sub)}, p={p:.1e})")
print("\nWorst states in 0.99-0.999 (no warning today):")
for r in sorted([r for r in rows if 0.99 <= r["x2_printed"] < 0.999],
                key=lambda r: -max(r["edd_rel_l2"], 0 if r["zero"] else (r["rhoT_rel_l2"] or 0)))[:12]:
    print(f"  {r['case']:13} S{r['state']:<2} x2 {r['x2_printed']:.4f} EDD {r['edd_rel_l2']:.2f} "
          f"rhoT {('zero' if r['zero'] else f'{r[chr(114)+chr(104)+chr(111)+chr(84)+chr(95)+chr(114)+chr(101)+chr(108)+chr(95)+chr(108)+chr(50)]:.2f}')} "
          f"(X cut {('-' if r['zero'] or r['rhoT_X'] is None else f'{r[chr(114)+chr(104)+chr(111)+chr(84)+chr(95)+chr(88)]:.2f}')}) "
          f"max/log {r.get('rhoT_max_all_over_log') or 0:.2f} err/log {r.get('rhoT_max_err_over_log') or 0:.2f}")
