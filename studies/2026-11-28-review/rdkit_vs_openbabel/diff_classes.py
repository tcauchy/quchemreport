import json, sys, numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.data_enrichment.mep_surface import symmetry_classes
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds
RDLogger.DisableLog("rdApp.*")
from openbabel import openbabel as ob
BOHR=0.52917721092
M="/home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology/mesh/"
data=json.load(open(sys.argv[1]))
logs={}
for i in range(3):
    for l in open(f"/home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology/results_{i}.jsonl"):
        r=json.loads(l); logs.setdefault(r["mesh"].split("/")[-1] if r.get("mesh") else None, r["log"])
for k in ("031.npz","032.npz"):
    d=np.load(M+k); Z=d["Zs"]; g=d["geo"]*BOHR
    print("==",k, logs.get(k), "charge?")
    ob_p=[tuple(x) for x in data[k]["ob"]]; rd_p=[tuple(x) for x in data[k]["rd"]]
    D=np.linalg.norm(g[:,None]-g[None],axis=2)
    for cls in rd_p:
        if cls not in ob_p:
            sub=[c for c in ob_p if set(c)<=set(cls)]
            # geometric equivalence: sorted distance fingerprints
            fp=[np.sort(D[i]) for i in cls]
            spread=max(np.abs(fp[0]-f).max() for f in fp)
            print(" RDKit class", cls, "Z", [int(Z[i]) for i in cls], "= OB classes", sub, f"max fingerprint diff {spread:.3f} A")
    # bond comparison
    m=ob.OBMol()
    for z,x in zip(Z,g):
        a=m.NewAtom(); a.SetAtomicNum(int(z)); a.SetVector(*map(float,x))
    m.ConnectTheDots(); m.PerceiveBondOrders()
    obb={tuple(sorted((b.GetBeginAtomIdx()-1,b.GetEndAtomIdx()-1))):b.GetBondOrder() for b in ob.OBMolBondIter(m)}
    xyz=f"{len(Z)}\n\n"+"\n".join(f"{Chem.GetPeriodicTable().GetElementSymbol(int(z))} {a} {b} {c}" for z,(a,b,c) in zip(Z,g))
    mol=Chem.MolFromXYZBlock(xyz); rdDetermineBonds.DetermineConnectivity(mol)
    rdb={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds()}
    print(" bonds OB only", sorted(set(obb)-rdb), "RDKit only", sorted(rdb-set(obb)))
    print(" OB bond orders in merged classes:", {b:o for b,o in obb.items() if o!=1 and any(b[0] in c and len(c)>1 for c in rd_p if c not in ob_p)})
