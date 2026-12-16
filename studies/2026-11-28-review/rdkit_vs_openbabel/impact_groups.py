"""Rerun the real grouping (mep_surface_extrema) on the saved meshes with the Open Babel classes and
with the RDKit classes; the mesh and the MEP values are injected in place of the grid steps."""
import sys, numpy as np, scipy.interpolate
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
sys.path.insert(0, "/tmp/claude-1000/-home-mcadmin/52e28dda-8b14-4ab8-b30e-21938391bd24/scratchpad")
import quchemreport.data_enrichment.mep_surface as ms
from compare_classes import rdkit_classes
M = "/home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology/mesh/"
ob_classes = ms.symmetry_classes
for k in sys.argv[1:]:
    d = np.load(M + k)
    ms.isosurface = lambda *a, **kw: (d["points"], d["triangles"])
    scipy.interpolate.RegularGridInterpolator = lambda *a, **kw: (lambda p: d["values"])
    g = np.zeros((2, 1, 1))
    res = {}
    for name, fn in (("OB", ob_classes), ("RDKit", lambda Z, c: rdkit_classes(np.asarray(Z), np.asarray(c)))):
        ms.symmetry_classes = fn
        ex = ms.mep_surface_extrema(None, None, g, g, g, d["geo"], atoms_Z=d["Zs"])
        res[name] = [(e["group"], e["kind"], round(e["value"] * 627.509, 2), e["atom"]) for e in ex]
        print(k, name, "extrema kept", len(ex), "groups", len({e["group"] for e in ex}))
    if res["OB"] != res["RDKit"]:
        for a, b in zip(res["OB"], res["RDKit"]):
            print("   ", a, "|", b, "" if a == b else "  <-- differs")
    else:
        print("   identical table")
