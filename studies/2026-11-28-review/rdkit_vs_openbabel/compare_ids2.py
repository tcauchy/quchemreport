"""InChI, SMILES, monoisotopic mass: Open Babel as in scanlog (pybel.readstring('xyz'), no charge)
vs RDKit, two ways: (a) DetermineBonds with the log's charge (bond orders, may be slow), limited to
TIMEOUT s per molecule; (b) fallback DetermineConnectivity only. Records the time of (a)."""
import glob, json, sys, time, multiprocessing as mp, numpy as np
TIMEOUT = 60
T = "/home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology/"
BOHR = 0.52917721092

def xyz_of(f):
    from rdkit import Chem
    PT = Chem.GetPeriodicTable(); d = np.load(f); Z = d["Zs"]; g = d["geo"] * BOHR
    return f"{len(Z)}\n\n" + "\n".join(f"{PT.GetElementSymbol(int(z))} {a:.8f} {b:.8f} {c:.8f}" for z, (a, b, c) in zip(Z, g)), len(Z)

def rd_ids(xyz, charge, orders, q):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdDetermineBonds, Descriptors
    from rdkit.Chem.inchi import MolToInchi
    RDLogger.DisableLog("rdApp.*")
    t = time.time(); m = Chem.MolFromXYZBlock(xyz)
    try:
        if orders:
            rdDetermineBonds.DetermineBonds(m, charge=int(charge))
        else:
            rdDetermineBonds.DetermineConnectivity(m)
        inchi = MolToInchi(m) or ""
        smi = Chem.MolToSmiles(Chem.RemoveHs(m, sanitize=False))
        q.put(dict(inchi=inchi, smi=smi, mass=Descriptors.ExactMolWt(m), seconds=time.time() - t, error=""))
    except Exception as e:
        q.put(dict(inchi="", smi="", mass=None, seconds=time.time() - t, error=type(e).__name__ + ": " + str(e)[:80]))

def run(xyz, charge, orders):
    q = mp.Queue(); p = mp.Process(target=rd_ids, args=(xyz, charge, orders, q)); p.start(); p.join(TIMEOUT)
    if p.is_alive():
        p.terminate(); return dict(inchi="", smi="", mass=None, seconds=TIMEOUT, error="timeout")
    return q.get()

def one(f):
    from openbabel import pybel, openbabel as ob
    ob.obErrorLog.SetOutputLevel(0)
    xyz, n = xyz_of(f); k = f.split("/")[-1]
    o = pybel.readstring("xyz", xyz)
    res = dict(k=k, n=n, charge=INFO.get(k, ("?", 0))[1], log=INFO.get(k, ("?", 0))[0],
               ob=dict(inchi=o.write("inchi").strip(), smi=o.write("smi").split()[0], mass=o.OBMol.GetExactMass()))
    res["rd_orders"] = run(xyz, res["charge"], True)
    res["rd_conn"] = run(xyz, res["charge"], False)
    return res

INFO = {}
for i in range(3):
    for l in open(f"{T}results_{i}.jsonl"):
        r = json.loads(l)
        if r.get("mesh"):
            INFO[r["mesh"].split("/")[-1]] = (r["log"], r["charge"])

if __name__ == "__main__":
    print(json.dumps(one(sys.argv[1])), flush=True)
