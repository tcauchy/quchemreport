"""F4 (Lambda) and F6 (NTO X vs X + Y): summary of results/*.jsonl from lambda_nto.py."""
import glob, json
import numpy as np
rows = [json.loads(l[4:]) for f in sorted(glob.glob("results/*.jsonl")) for l in open(f) if l.startswith("ROW ")]
ok = [r for r in rows if r["lambda_peach"] is not None and r["lambda_report_all"] is not None]
check = max(abs(r["lambda_main_mine"] - r["lambda_report_all"]) for r in ok if r["lambda_main_mine"] is not None)
print(f"{len(rows)} states; self-check max |mine(main pairs) - report(all log)| = {check:.2e}")
print(f"weight of the pairs below |k| = 1e-3: max {max(r['k2_below_kmin'] / r['k2_total'] for r in ok):.1e} of sum k^2\n")
d_def = np.array([r["lambda_peach"] - r["lambda_report_default"] for r in ok if r["lambda_report_default"] is not None])
d_all = np.array([r["lambda_peach"] - r["lambda_report_all"] for r in ok])
for name, d in (("Peach - report (default log)", d_def), ("Peach - report (all-printed log)", d_all)):
    a = np.abs(d)
    print(f"F4 {name:35}: n {len(d)}, median |d| {np.median(a):.3f}, 90th pct {np.percentile(a, 90):.3f}, max {a.max():.3f}, mean d {d.mean():+.3f}")
for prog in ("gaussian", "orca"):
    a = np.abs([r["lambda_peach"] - r["lambda_report_default"] for r in ok if r["program"] == prog and r["lambda_report_default"] is not None])
    print(f"   {prog:8}: median {np.median(a):.3f}, max {a.max():.3f}")
print("\nF4 largest differences (Peach vs report on the default log):")
for r in sorted(ok, key=lambda r: -abs(r["lambda_peach"] - (r["lambda_report_default"] or r["lambda_report_all"])))[:10]:
    print(f"   {r['case']:13} S{r['state']:<2} pairs main {r['n_pairs_main']:2} all {r['n_pairs_kept']:4}  "
          f"Lambda report(default) {r['lambda_report_default']:.3f}  report(all) {r['lambda_report_all']:.3f}  Peach {r['lambda_peach']:.3f}")
print("\nF6 NTO, Gaussian full TD-DFT (X only vs X + Y), first pair:")
g = [r for r in rows if r["program"] == "gaussian"]
s_x = np.array([v["share_X"][0] for r in g for v in r["nto"].values()])
s_y = np.array([v["share_XplusY"][0] for r in g for v in r["nto"].values()])
hov = np.array([v["hole_overlap"] for r in g for v in r["nto"].values()])
eov = np.array([v["electron_overlap"] for r in g for v in r["nto"].values()])
y2 = np.array([v["y2_over_x2"] for r in g for v in r["nto"].values()])
print(f"   {len(s_x)} state-spins; share difference |X - (X+Y)|: median {np.median(abs(s_x - s_y)):.3f}, max {abs(s_x - s_y).max():.3f}")
print(f"   hole overlap: min {hov.min():.3f}, 10th pct {np.percentile(hov, 10):.3f}; electron overlap: min {eov.min():.3f}, 10th pct {np.percentile(eov, 10):.3f}")
print(f"   sum Y^2 / sum X^2: median {np.median(y2):.3f}, max {y2.max():.3f}")
print("   largest share differences:")
for r, v in sorted(((r, v) for r in g for v in r["nto"].values()), key=lambda rv: -abs(rv[1]["share_X"][0] - rv[1]["share_XplusY"][0]))[:8]:
    print(f"     {r['case']:13} S{r['state']:<2} share X {v['share_X']} X+Y {v['share_XplusY']} overlaps {v['hole_overlap']:.3f} {v['electron_overlap']:.3f} Y2/X2 {v['y2_over_x2']:.3f}")
