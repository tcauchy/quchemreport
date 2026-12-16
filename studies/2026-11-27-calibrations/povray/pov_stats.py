"""Mean colour (sRGB 0-255) of the purple lobe pixels and of all non-background pixels."""
import sys, numpy as np, colorsys
from PIL import Image
for f in sys.argv[1:]:
    a = np.asarray(Image.open(f).convert("RGB"), float)
    fg = a.min(axis=2) < 245
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    purple = fg & (r > g + 25) & (b > g + 5) & (r < 250)
    print(f"{f.split('/')[-1]:28s} purple px {purple.sum():6d} mean {a[purple].mean(axis=0).round(0)}   fg mean L {a[fg].mean():.0f}")
