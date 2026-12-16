"""Extract small arrays from the acetone computed_data pickle for rendering tests."""
import sys, pickle, numpy as np
sys.setrecursionlimit(100000)
from quchemreport.data_enrichment import calc_orb
from quchemreport.utility_services.parameters import obk_step
pkl, out = sys.argv[1], sys.argv[2]
cd = pickle.load(open(pkl, "rb"))
ref_id = 0
mo = cd.derived.wavefunction.MO_analysis.MO_diagrams.restricted
print("MO labels", mo.labels)
k = 2
sl = (slice(None, None, k),) * 3
d = dict(geom=np.array(cd.results.geometry.elements_3D_coords[ref_id]), pairs=np.array(cd.molecule.connectivity.atom_pairs[ref_id]),
         Z=np.array(cd.molecule.atoms_Z[ref_id]))
i = mo.labels.index("homo")
d.update(mo=mo.discretized_MO_voxels[i][sl], mx=mo.grid_X[sl], my=mo.grid_Y[sl], mz=mo.grid_Z[sl])
for li, td in enumerate(cd.derived.excited_states.TD_output):
    if td:
        es = cd.derived.excited_states
        d.update(edd=td[0][0], ex=es.grid_X[li], ey=es.grid_Y[li], ez=es.grid_Z[li]); print("EDD from log", li); break
ref = cd.derived.excited_states.nto_reference
for li, states in enumerate(cd.derived.excited_states.nto_pairs):
    if states:
        p = states[0]["pairs"][0]
        data, x, y, z = calc_orb.nto_pair(ref, p["hole"], p["electron"], grid_step=obk_step, nproc=16, reduction=2)
        d.update(nto=np.array(data), nx=x, ny=y, nz=z, ngeom=np.array(ref.results.geometry.elements_3D_coords),
                 npairs=np.array(ref.molecule.connectivity.atom_pairs), nZ=np.array(ref.molecule.atoms_Z)); print("NTO state", states[0]["state"]); break
np.savez_compressed(out, **d)
print({k: getattr(v, "shape", None) for k, v in d.items()})
