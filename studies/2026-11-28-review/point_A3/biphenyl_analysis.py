"""A3, biphenyl (Thomas's request 06/12/2026): chiral twisted conformation of an achiral compound.
Torsion, distance to the mirror image, rotatory strengths (twisted vs planar = noise), torsion barriers.
usage (repository root): python biphenyl_analysis.py"""
import gzip, io, logging
import numpy as np
import cclib
from quchemreport.utility_services import molecule_graph
from quchemreport.utility_services.geometry import superposition_rmsd

D = "validation/revue_complete_20261128/point_A3/biphenyl/gaussian/biphenyl/"
KCAL = 627.509474   # kcal/mol per hartree
def read(name):
    return cclib.io.ccread(io.StringIO(gzip.open(D + name + ".log.gz", "rt").read()), loglevel=logging.ERROR)
def dihedral(x, a, b, c, d):
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 /= np.linalg.norm(b1); v = b0 - b0 @ b1 * b1; w = b2 - b2 @ b1 * b1
    return np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w))
def chirality(z, x):
    mol = molecule_graph.connectivity_molecule(z, x)
    perms = mol.GetSubstructMatches(mol, uniquify=False, useChirality=False, maxMatches=100000)
    return min(superposition_rmsd((x * [1, 1, -1])[list(p)], x) for p in perms)
res = {}
for name in ("OPT", "PLANAR", "PERP"):
    d = read(name); x = d.atomcoords[-1]
    e = d.scfenergies[-1] / 27.211386245988   # cclib eV -> hartree
    g = getattr(d, "freeenergy", None); zpe = getattr(d, "zpve", None)
    res[name] = (e, zpe, g)
    print(f"{name:7s} torsion {dihedral(x, 4, 5, 6, 7):7.2f} deg   distance to mirror image {chirality(list(d.atomnos), x):.2e} A   "
          f"imaginary {sum(f < 0 for f in d.vibfreqs)}   E {e:.6f} Eh")
for name in ("PLANAR", "PERP"):
    de = (res[name][0] - res["OPT"][0]) * KCAL
    dg = (res[name][2] - res["OPT"][2]) * KCAL if res[name][2] is not None else float("nan")
    print(f"barrier {name:7s}: dE {de:5.2f} kcal/mol, dG(298 K) {dg:5.2f} kcal/mol (rigid-rotor harmonic, imaginary mode left out by Gaussian)")
for name in ("TD", "TD_PLANAR"):
    d = read(name)
    print(f"{name:9s} R (1e-40 cgs):", " ".join(f"{r:8.3f}" for r in d.etrotats), "\n          f:", " ".join(f"{o:8.4f}" for o in d.etoscs),
          "\n          E (eV):", " ".join(f"{e / 8065.544:8.3f}" for e in d.etenergies))
