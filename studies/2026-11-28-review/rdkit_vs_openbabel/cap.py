import sys, json, time, numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from rdkit.Chem import rdDetermineBonds
from quchemreport.utility_services.molecule_graph import connectivity_molecule
f = sys.argv[1]; d = np.load(f); k = f.split("/")[-1]
T = "/home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology/"
charge = 0
for i in range(3):
    for l in open(f"{T}results_{i}.jsonl"):
        r = json.loads(l)
        if r.get("mesh", "").endswith(k): charge = r["charge"]
out = {"k": k, "n": len(d["Zs"]), "charge": charge}
for it in (10**4, 10**5, 10**6):
    m = connectivity_molecule(d["Zs"], d["geo"] * 0.52917721092); t = time.time()
    try:
        rdDetermineBonds.DetermineBondOrders(m, charge=int(charge), maxIterations=it); res = "ok"
    except Exception as e:
        res = type(e).__name__ + ":" + str(e)[:40]
    out[str(it)] = (res, round(time.time() - t, 3))
print(json.dumps(out), flush=True)
