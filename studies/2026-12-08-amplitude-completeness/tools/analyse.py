"""Point 2b: bands of sum X^2 per program / mode / printing (census.jsonl)."""
import json, collections, os
rows = [json.loads(l) for l in open("census.jsonl") if '"error"' not in l]
import gzip, re
_printing = {}
def printing(r):
    """'all printed' when the input echo asks for every amplitude (Gaussian IOp(9/40=n),
    ORCA tprint below the default 0.01), else 'default'."""
    f = r["file"]
    if f not in _printing:
        text = (gzip.open(f, "rt", errors="replace") if f.endswith(".gz") else open(f, errors="replace")).read(200000)
        m = re.search(r"\btprint\s+([0-9.eE+-]+)", text, re.IGNORECASE)
        # Gaussian: the overlay summary (lines " 9/...") is not wrapped like the route
        full = bool(re.search(r"^ 9/[^\n]*\b40=", text, re.MULTILINE)) or (m is not None and float(m.group(1)) < 0.01)
        _printing[f] = "all printed" if full else "default"
    return _printing[f]
def band(x):
    for lo, name in ((1.0, ">=1"), (0.999, "0.999-1"), (0.995, "0.995-0.999"), (0.99, "0.99-0.995"), (0.95, "0.95-0.99"), (0.0, "<0.95")):
        if x >= lo: return name
bands = [">=1", "0.999-1", "0.995-0.999", "0.99-0.995", "0.95-0.99", "<0.95"]
groups = collections.defaultdict(list)
for r in rows:
    groups[(r["program"], r["mode"], printing(r))].append(r)
print(f"{'program':9} {'mode':5} {'printing':12} {'n':>4} " + " ".join(f"{b:>11}" for b in bands))
for key in sorted(groups):
    g = groups[key]; c = collections.Counter(band(r["x2"]) for r in g)
    print(f"{key[0]:9} {key[1]:5} {key[2]:12} {len(g):4} " + " ".join(f"{c[b]:11}" for b in bands))
print("\nStates of default-printing logs between 0.99 and 0.999 (the band in question):")
for r in sorted(rows, key=lambda r: (r["program"], r["file"], r["state"])):
    if printing(r) == "default" and 0.99 <= r["x2"] < 0.999:
        print(f"  {r['program']:8} {r['mode']:4} {r['x2']:.4f} n={r['n']:2} min|c|={r['min_abs_c']:.3f} "
              f"{os.path.relpath(r['file'], '/home/mcadmin')} S{r['state']} {r['sym']}")
print("\nmin |c| printed, default logs (printing threshold):")
for p in ("gaussian", "orca"):
    v = [r["min_abs_c"] for r in rows if r["program"] == p and printing(r) == "default" and r["min_abs_c"]]
    print(f"  {p}: min {min(v):.4f}, 1st percentile {sorted(v)[len(v)//100]:.4f}")
