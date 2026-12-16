"""Compare two report folders: every file present in both; text files must be identical (after
replacing the folder names), pictures identical to the pixel (number of differing pixels and
largest difference otherwise)."""
import sys, os, filecmp
import numpy as np
from PIL import Image
a, b = sys.argv[1], sys.argv[2]
fa, fb = set(os.listdir(a)), set(os.listdir(b))
print("only in", a, sorted(fa - fb)); print("only in", b, sorted(fb - fa))
same = diff = 0
for f in sorted(fa & fb):
    pa, pb = os.path.join(a, f), os.path.join(b, f)
    if f.endswith(".png"):
        x = np.asarray(Image.open(pa)).astype(int); y = np.asarray(Image.open(pb)).astype(int)
        if x.shape != y.shape:
            print("DIFF shape", f, x.shape, y.shape); diff += 1; continue
        d = np.abs(x - y).max(axis=-1) if x.ndim == 3 else np.abs(x - y)
        if d.max() == 0: same += 1
        else: diff += 1; print("DIFF picture", f, "pixels", int((d > 0).sum()), "max", int(d.max()))
    elif f.endswith((".pdf", ".aux", ".log", ".out")):
        continue  # PDF: dates inside; LaTeX logs
    else:
        ta = open(pa, errors="replace").read().replace(a, "<DIR>").replace(os.path.basename(a.rstrip("/")), "<D>")
        tb = open(pb, errors="replace").read().replace(b, "<DIR>").replace(os.path.basename(b.rstrip("/")), "<D>")
        if ta == tb: same += 1
        else:
            diff += 1
            la, lb = ta.splitlines(), tb.splitlines()
            first = next((i for i, (u, v) in enumerate(zip(la, lb)) if u != v), min(len(la), len(lb)))
            print("DIFF text", f, "line", first + 1, "|", la[first][:100] if first < len(la) else "", "|", lb[first][:100] if first < len(lb) else "")
print(f"identical {same}, different {diff}")
