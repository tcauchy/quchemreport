"""Compare the JSON exports of the ORCA 6.1 and ORCA 7.0 acetone reports (12/12/2026).

Usage: python -I compare_json.py out_v61/acetone_v61/acetone_v61_results.json out_v70/.../..._results.json

Prints, per path (list indices replaced by [*]), the largest relative difference of the numbers,
the strings that differ, and the paths present in one file only. A relative difference of 2 on
numbers of the same magnitude is a sign flip (arbitrary phase of an orbital or a mode).
"""
import json
import math
import re
import sys
from collections import defaultdict

worst = defaultdict(float)       # path -> largest relative difference
flips = defaultdict(int)         # path -> number of sign flips
strings = {}                     # path -> (a, b), first difference
only = {"a": set(), "b": set()}  # paths in one file only
counts = defaultdict(int)


def generic(path):
    return re.sub(r"\[\d+\]", "[*]", path)


def walk(a, b, path):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            p = f"{path}.{k}"
            if k not in b:
                only["a"].add(generic(p))
            elif k not in a:
                only["b"].add(generic(p))
            else:
                walk(a[k], b[k], p)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            strings.setdefault(generic(path), (f"length {len(a)}", f"length {len(b)}"))
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        g = generic(path)
        counts[g] += 1
        if a == b or (isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b)):
            return
        scale = max(abs(a), abs(b))
        rel = abs(a - b) / scale if scale else 0.0
        if rel > 1.5 and abs(abs(a) - abs(b)) <= 1e-3 * scale:
            flips[g] += 1
            return
        worst[g] = max(worst[g], rel)
    elif a != b:
        strings.setdefault(generic(path), (repr(a)[:80], repr(b)[:80]))


with open(sys.argv[1]) as fa, open(sys.argv[2]) as fb:
    walk(json.load(fa), json.load(fb), "")

print(f"{sum(counts.values())} numbers compared on {len(counts)} paths")
print("\nLargest relative differences (sign flips apart), > 1e-6:")
for p, r in sorted(worst.items(), key=lambda x: -x[1]):
    if r > 1e-6:
        print(f"  {r:9.2e}  {p}  ({counts[p]} values)")
print("\nSign flips (|a| = |b|, opposite signs):")
for p, n in sorted(flips.items()):
    print(f"  {n:6d} / {counts[p]:6d}  {p}")
print("\nStrings or lengths that differ:")
for p, (x, y) in sorted(strings.items()):
    print(f"  {p}: {x}  ->  {y}")
for side in ("a", "b"):
    print(f"\nOnly in {sys.argv[1 if side == 'a' else 2]}:")
    for p in sorted(only[side]):
        print(f"  {p}")
