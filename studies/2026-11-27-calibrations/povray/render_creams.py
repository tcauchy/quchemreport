"""Render HOMO, EDD S1 and NTO S1 hole of acetone with several negative (cream) colours."""
import sys, numpy as np
from quchemreport.visualization_engine import visu_mayavi as vm
from quchemreport.utility_services import parameters as P
npz, outdir = sys.argv[1], sys.argv[2]
d = np.load(npz)
vm.set_image_size(700)
cands = sys.argv[3:]
for h in cands:
    rgb = P.hex_to_rgb(h)
    for kind in ("MO", "EDD", "NTO"):
        P.surface_colors[kind]["negative"] = rgb
    tag = h.strip("#")
    vm.viz_MO([d["mo"]], d["mx"], d["my"], d["mz"], d["geom"].tolist(), d["pairs"].tolist(), d["Z"].tolist(),
              file_name=f"{outdir}/{tag}", labels=["homo"], reduction=1)
    vm.viz_EDD([d["edd"]], d["ex"], d["ey"], d["ez"], d["geom"].tolist(), d["pairs"].tolist(), d["Z"].tolist(), "Singlet",
               file_name=f"{outdir}/{tag}", labels=[1], reduction=2)
    vm.viz_MO([d["nto"][0]], d["nx"], d["ny"], d["nz"], d["ngeom"].tolist(), d["npairs"].tolist(), d["nZ"].tolist(),
              file_name=f"{outdir}/{tag}-NTO", labels=["hole"], kind="NTO", reduction=1)
