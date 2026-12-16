import json, sys, numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.utility_services.molecule_graph import identifiers
old = {}
for l in open(sys.argv[1]):
    r = json.loads(l)
    if "error" not in r: old[(r["file"], r["step"])] = r["model"]["molecule"]
rows = []
for l in open(sys.argv[2]):
    r = json.loads(l)
    if "error" in r: continue
    m = r["model"]; o = old[(r["file"], r["step"])]
    ids = identifiers(m["molecule"]["atoms_Z"], np.array(m["results"]["geometry"]["elements_3D_coords"]).reshape(-1, 3), m["molecule"]["charge"])
    rows.append((r["file"], m["molecule"]["charge"], m["molecule"]["multiplicity"], o["inchi"], ids.inchi, o["smi"], ids.smiles, o["monoisotopic_mass"], ids.monoisotopic_mass, ids.note))
same_inchi = sum(r[3] == r[4] for r in rows)
print(f"{len(rows)} models; InChI identical {same_inchi}; RDKit failed {sum(r[4] is None for r in rows)}")
for r in rows:
    if r[3] != r[4] or abs(r[7] - r[8]) > 1e-6:
        print(f"{r[0]} q={r[1]} mult={r[2]}\n   OB {r[3]}  {r[5]}  {r[7]:.5f}\n   RD {r[4]}  {r[6]}  {r[8]:.5f}  {r[9] or ''}")
print("SMILES spelling changes (same InChI):", sorted({(r[5], r[6]) for r in rows if r[3] == r[4] and r[5] != r[6]}))
