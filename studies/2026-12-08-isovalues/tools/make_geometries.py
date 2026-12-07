"""Start geometries of the new calculations of the iso-value study (07/12/2026).
Push-pull series H2N-(CH=CH)n-NO2, all-trans (SMILES with / \\), RDKit ETKDG + MMFF, seed 20261207.
Ferrocene: eclipsed D5h built from bond lengths (C-C 1.43 A, C-H 1.08 A, Fe-ring centroid 1.66 A;
the optimization refines them)."""
import math, os, sys
from rdkit import Chem
from rdkit.Chem import AllChem
OUT = sys.argv[1]
for n in (1, 2, 3, 4, 6, 8):
    smi = "N" + "/C=C" * n + "/[N+](=O)[O-]"
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    assert AllChem.EmbedMolecule(m, randomSeed=20261207) == 0
    AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    stereo = [b.GetStereo().name for b in m.GetBonds() if b.GetStereo().name != "STEREONONE"]
    conf = m.GetConformer()
    with open(os.path.join(OUT, f"pushpull_n{n}.xyz"), "w") as fd:
        fd.write(f"{m.GetNumAtoms()}\n{smi} RDKit ETKDG+MMFF seed 20261207, bonds {stereo}\n")
        for a in m.GetAtoms():
            p = conf.GetAtomPosition(a.GetIdx())
            fd.write(f"{a.GetSymbol():2s} {p.x:12.6f} {p.y:12.6f} {p.z:12.6f}\n")
    print(n, smi, m.GetNumAtoms(), "atoms", stereo)
R = 1.43 / (2 * math.sin(math.pi / 5)); RH = R + 1.08
lines = ["Fe 0.0 0.0 0.0"]
for z in (1.66, -1.66):
    for k in range(5):
        t = 2 * math.pi * k / 5
        lines.append(f"C {R*math.cos(t):.6f} {R*math.sin(t):.6f} {z:.6f}")
        lines.append(f"H {RH*math.cos(t):.6f} {RH*math.sin(t):.6f} {z:.6f}")
with open(os.path.join(OUT, "ferrocene.xyz"), "w") as fd:
    fd.write(f"{len(lines)}\nferrocene eclipsed D5h from bond lengths\n" + "\n".join(lines) + "\n")
print("ferrocene", len(lines), "atoms")
