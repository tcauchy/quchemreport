"""Step 3b audit, detail: compare OLD/<case> and NEW/<case> (detail_run.py): values whose relative
change exceeds 1e-6 with their absolute values, the MEP extrema, and the pixels of the pictures.
usage: python detail_compare.py OLD NEW case1 ...   (cwd = a checkout, for tests.snapshot)
"""
import os, sys
import numpy as np
from PIL import Image
sys.path.insert(0, ".")
from tests import snapshot  # noqa: E402
old_dir, new_dir = sys.argv[1], sys.argv[2]

def walk(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in a and k in b:
                walk(a[k], b[k], f"{path}.{k}", out)
            else:
                out.append((path + "." + k, "presence", a.get(k), b.get(k)))
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, "length", len(a), len(b)))
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]", out)
    elif a != b and isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if a == 0 or abs(b / a - 1) > 1e-6:
            out.append((path, "value", a, b))

for name in sys.argv[3:]:
    _, va, _, fa = snapshot.collect(name, f"{old_dir}/{name}")
    _, vb, _, fb = snapshot.collect(name, f"{new_dir}/{name}")
    diffs = []
    walk(va, vb, "", diffs)
    print(f"== {name}: {len(diffs)} values with |new/old - 1| > 1e-6")
    for path, kind, a, b in diffs:
        if kind == "value":
            print(f"   {path}: {a!r} -> {b!r}  (abs {b - a:+.3e}, rel {(b / a - 1) if a else float('nan'):+.2e})")
        else:
            print(f"   {path}: {kind} {a!r} -> {b!r}")
    for label, v in (("old", va), ("new", vb)):
        try:
            ext = v["computed_data"]["derived"]["wavefunction"]["MEP_maps"]["surface_extrema"]
            print(f"   MEP extrema {label}: " + "; ".join(
                f"{e.get('kind')} {e.get('value'):+.6f} prom {e.get('prominence')} atom {e.get('nearest_atom', e.get('atom'))}"
                for e in ext))
        except (KeyError, TypeError) as exc:
            print("   MEP extrema", label, "n/a", exc)
    for f in sorted(set(fa) | set(fb)):
        if f.endswith(".png") and fa.get(f) != fb.get(f):
            p, q = (os.path.join(d, name, "output", f) for d in (old_dir, new_dir))
            if os.path.exists(p) and os.path.exists(q):
                x = np.asarray(Image.open(p).convert("RGB"), dtype=int)
                y = np.asarray(Image.open(q).convert("RGB"), dtype=int)
                if x.shape != y.shape:
                    print(f"   picture {f}: size {x.shape} -> {y.shape}")
                    continue
                d = np.abs(x - y).max(axis=2)
                print(f"   picture {f}: {np.count_nonzero(d)} pixels differ of {d.size} "
                      f"({100 * np.count_nonzero(d) / d.size:.3f} %), max channel {d.max()}")
