"""Measured POV-Ray tolerance: all pairs of runs of the same case, picture by picture.
usage: pov_tolerance.py OUT.json RUN_DIR... ; prints, per picture, the largest share of
different pixels and the largest channel difference over all pairs."""
import itertools, json, os, sys, glob
import numpy as np
from PIL import Image
out, runs = sys.argv[1], sys.argv[2:]
names = sorted(os.path.relpath(p, os.path.join(runs[0], "output"))
               for p in glob.glob(os.path.join(runs[0], "output", "**", "*.png"), recursive=True))
res = {}
for n in names:
    imgs = [np.asarray(Image.open(os.path.join(r, "output", n)).convert("RGBA"), dtype=np.int16) for r in runs]
    share, chan, mean = 0.0, 0, 0.0
    for a, b in itertools.combinations(imgs, 2):
        d = np.abs(a - b)
        share = max(share, float(np.any(d > 0, axis=-1).mean()))
        chan = max(chan, int(d.max()))
        mean = max(mean, float(d[..., :3].mean()))
    res[n] = {"max_pixel_share": share, "max_channel": chan, "max_mean_channel_diff": mean}
json.dump({"runs": runs, "pairs": len(runs) * (len(runs) - 1) // 2, "pictures": res}, open(out, "w"), indent=1)
vals = [v for v in res.values() if v["max_pixel_share"] > 0]
print(f"{len(names)} pictures, {len(vals)} differ, pairs {len(runs)*(len(runs)-1)//2}")
print(f"largest share of different pixels {100*max(v['max_pixel_share'] for v in vals):.2f} %, "
      f"largest channel difference {max(v['max_channel'] for v in vals)}, "
      f"largest mean channel difference {max(v['max_mean_channel_diff'] for v in vals):.3f}/255")
for n, v in sorted(res.items(), key=lambda kv: -kv[1]["max_pixel_share"])[:6]:
    print(f"  {n}: {100*v['max_pixel_share']:.2f} %, channel {v['max_channel']}, mean {v['max_mean_channel_diff']:.3f}")
print("unchanged:", [n for n, v in res.items() if v["max_pixel_share"] == 0])
