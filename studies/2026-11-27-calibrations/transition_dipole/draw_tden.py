"""Draw transition density pictures of a few states (quick visual check)."""
import sys, contextlib, io, tempfile, os
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
from quchemreport.data_enrichment import calc_orb, compute
from quchemreport.visualization_engine import visu_mayavi
path, solver, out = sys.argv[1], sys.argv[2], sys.argv[3]
states = [int(x) for x in sys.argv[4].split(",")]
os.makedirs(out, exist_ok=True)
with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
    m = [logfile_to_obj(s) for s in split_logfile(path, solver, tmp)][-1]
es = m.results.excited_states
T = [es.et_transitions[k - 1] for k in states]; D = [es.et_deexcitations[k - 1] for k in states]
with contextlib.redirect_stdout(io.StringIO()):
    res, X, Y, Z = calc_orb.TD(m, T, grid_step=0.15, nproc=16, deexcitations=D)
visu_mayavi.set_image_size(600)
geo = m.results.geometry.elements_3D_coords; pairs = m.molecule.connectivity.atom_pairs; Zs = m.molecule.atoms_Z
visu_mayavi.set_reference_geometry(geo, pairs, Zs)
for j, k in enumerate(states):
    tdm = compute.transition_dipole(res[j], es.et_eldips[k - 1], es.et_sym[k - 1], T[j])
    visu_mayavi.viz_TDEN([res[j][3]], X, Y, Z, geo, pairs, Zs, es.et_sym[k - 1], dipole=[tdm["dipole"]],
                         centre=[tdm["centre"]], file_name=out + "/img", labels=[k])
print(sorted(os.listdir(out)))
