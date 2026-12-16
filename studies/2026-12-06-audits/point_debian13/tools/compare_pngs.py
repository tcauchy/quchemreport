import sys, os, glob
import numpy as np
from PIL import Image
ref, *others = sys.argv[1:]
for case in ("o2_g09", "hcfclbr_g09"):
    rdir = ref.replace("CASE", case)
    names = sorted(os.path.basename(p) for p in glob.glob(os.path.join(rdir, "*.png")))
    for o in others:
        odir = o.replace("CASE", case)
        diff = []
        for n in names:
            a = np.asarray(Image.open(os.path.join(rdir, n)).convert("RGB")).astype(int)
            p = os.path.join(odir, n)
            if not os.path.exists(p): diff.append((n, "MISSING")); continue
            b = np.asarray(Image.open(p).convert("RGB")).astype(int)
            if a.shape != b.shape: diff.append((n, "SHAPE")); continue
            m = np.any(a != b, axis=2)
            if m.any(): diff.append((n, int(m.sum()), int(np.abs(a-b).max())))
        print(f"{case}: {o.split('/')[0]}: {len(names)-len(diff)}/{len(names)} identical; differ: {diff}")
