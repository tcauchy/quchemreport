"""Summary of the iso-value measures (existing_logs/*/measures.jsonl, new_calculations/measures/*/measures.jsonl).
usage: python analyse.py  -> tables on stdout
"""
import glob, json, collections, statistics as st
rows = []
for f in sorted(glob.glob("existing_logs/*/measures.jsonl") + glob.glob("new_calculations/measures/*/measures.jsonl")):
    rows += [json.loads(l) for l in open(f)]
KINDS = collections.OrderedDict()
for r in rows:
    KINDS.setdefault(r["kind"], []).append(r)
def q(v, p): v = sorted(v); return v[min(len(v)-1, int(p*len(v)))]
print("pictures:", len(rows), {k: len(v) for k, v in KINDS.items()})
for k, rs in KINDS.items():
    fam = rs[0]["family"]
    print(f"\n=== {k} ({fam}), {len(rs)} pictures")
    fx = list(rs[0]["fixed"])
    print("share of w enclosed at fixed c: min / 10th pct / median   (n empty sign)")
    for c in fx:
        s = [r["fixed"][c]["share"] for r in rs]
        ne = sum(r["fixed"][c]["empty_pos"] or r["fixed"][c]["empty_neg"] for r in rs)
        print(f"  c={c:<7} {min(s):.2f} / {q(s,.1):.2f} / {st.median(s):.2f}   empty sign: {ne}")
    for sh in ("0.8", "0.9"):
        iso = [r["common"][sh]["iso"] for r in rs]
        print(f"  common iso at {sh}: min {min(iso):.4g}  median {st.median(iso):.4g}  max {max(iso):.4g}")

# Rule c = min(fixed, common iso enclosing X): share of pictures where the fallback is used
print("\n=== fallback rate of c = min(fixed, iso_X) (pictures where the fixed c encloses less than X)")
for fam, fixeds in (("orbital", ["0.02", "0.03", "0.04", "0.05"]), ("density", ["0.001", "0.0025", "0.005"])):
    rs = [r for r in rows if r["family"] == fam and max(r["max_pos"], r["max_neg"]) > 1e-8]
    print(f"{fam} ({len(rs)} pictures, zero fields left out)")
    for c in fixeds:
        print(f"  fixed {c:<7}" + "".join(
            f"  X={X}: {sum(r['fixed'][c]['share'] < float(X) for r in rs) / len(rs):5.0%}" for X in ("0.5", "0.7", "0.8")))

# Thomas's rule (08/12/2026): fixed value kept while its share lies in [lo, hi], else the common
# iso enclosing lo (floor) or hi (ceiling). Orbitals 0.05 in [30 %, 80 %], densities 0.0025 in [15 %, 50 %].
print("\n=== rule T: fixed within [lo, hi] (share at the fixed value), per kind")
T = {"orbital": ("0.05", 0.30, 0.80), "density": ("0.0025", 0.15, 0.50)}
for k, rs in KINDS.items():
    rs = [r for r in rs if max(r["max_pos"] or 0, r["max_neg"] or 0) > 1e-8]
    c, lo, hi = T[rs[0]["family"]]
    s = [r["fixed"][c]["share"] for r in rs]
    n = len(s)
    print(f"  {k:19} n={n:3}  floor (<{lo:.0%}): {sum(x < lo for x in s) / n:4.0%}   fixed: "
          f"{sum(lo <= x <= hi for x in s) / n:4.0%}   ceiling (>{hi:.0%}): {sum(x > hi for x in s) / n:4.0%}")
