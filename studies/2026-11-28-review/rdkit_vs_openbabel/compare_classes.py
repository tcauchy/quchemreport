"""Compare atom symmetry classes: Open Babel OBGraphSym (current code) vs RDKit
CanonicalRankAtoms(breakTies=False) on bonds perceived by RDKit, on the 146 MEP study meshes."""
import sys, glob, json
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.data_enrichment.mep_surface import symmetry_classes
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds
RDLogger.DisableLog("rdApp.*")
BOHR = 0.52917721092
SYM = Chem.GetPeriodicTable()

def rdkit_classes(Z, coords, chirality=False):
    xyz = f"{len(Z)}\n\n" + "\n".join(f"{SYM.GetElementSymbol(int(z))} {x:.8f} {y:.8f} {w:.8f}"
                                      for z, (x, y, w) in zip(Z, coords * BOHR))
    mol = Chem.MolFromXYZBlock(xyz)
    rdDetermineBonds.DetermineConnectivity(mol)
    if chirality:
        Chem.AssignStereochemistryFrom3D(mol)
    return list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=chirality))

def partition(c):
    d = {}
    for i, k in enumerate(c):
        d.setdefault(k, []).append(i)
    return sorted(tuple(v) for v in d.values())

out = {}
for f in sorted(glob.glob(sys.argv[1] + "/*.npz")):
    d = np.load(f)
    Z, geo = d["Zs"], d["geo"]
    ob = partition(symmetry_classes(Z, geo))
    rd = partition(rdkit_classes(Z, geo))
    rdc = partition(rdkit_classes(Z, geo, True))
    out[f.split("/")[-1]] = {"n": len(Z), "ob": ob, "rd": rd, "rd_chir": rdc}
json.dump(out, open(sys.argv[2], "w"))
same = sum(v["ob"] == v["rd"] for v in out.values())
same_c = sum(v["ob"] == v["rd_chir"] for v in out.values())
print(f"{len(out)} molecules; identical partitions: RDKit no chirality {same}, with chirality {same_c}")
for k, v in out.items():
    if v["ob"] != v["rd"]:
        print(k, v["n"], "OB classes", len(v["ob"]), "RDKit", len(v["rd"]), "RDKit+chir", len(v["rd_chir"]))
