import glob, numpy as np
from openbabel import openbabel as ob
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds
RDLogger.DisableLog("rdApp.*"); ob.obErrorLog.SetOutputLevel(0)
BOHR=0.52917721092; PT=Chem.GetPeriodicTable()
diff=0; nb=0
for f in sorted(glob.glob("/home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology/mesh/*.npz")):
    d=np.load(f); Z=d["Zs"]; g=d["geo"]*BOHR
    m=ob.OBMol()
    for z,x in zip(Z,g):
        a=m.NewAtom(); a.SetAtomicNum(int(z)); a.SetVector(*map(float,x))
    m.ConnectTheDots(); m.PerceiveBondOrders()
    obb={tuple(sorted((b.GetBeginAtomIdx()-1,b.GetEndAtomIdx()-1))) for b in ob.OBMolBondIter(m)}
    mol=Chem.MolFromXYZBlock(f"{len(Z)}\n\n"+"\n".join(f"{PT.GetElementSymbol(int(z))} {a:.8f} {b:.8f} {c:.8f}" for z,(a,b,c) in zip(Z,g)))
    rdDetermineBonds.DetermineConnectivity(mol)
    rdb={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in mol.GetBonds()}
    nb+=len(obb)
    if obb!=rdb:
        diff+=1; print(f.split("/")[-1], "Z", sorted({int(z) for z in Z}), "OB only", [(i,j,int(Z[i]),int(Z[j]),round(float(np.linalg.norm(g[i]-g[j])),2)) for i,j in obb-rdb], "RDKit only", [(i,j,int(Z[i]),int(Z[j]),round(float(np.linalg.norm(g[i]-g[j])),2)) for i,j in rdb-obb])
print(f"molecules with different bonds: {diff}/146; bonds in total {nb}")
