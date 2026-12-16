import sys, contextlib, io, tempfile
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
from quchemreport.data_enrichment import calc_orb, compute
path, solver = sys.argv[1], sys.argv[2]; n = int(sys.argv[3]) if len(sys.argv) > 3 else 10
with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
    m = [logfile_to_obj(s) for s in split_logfile(path, solver, tmp)][-1]
es = m.results.excited_states
T, D, eld = es.et_transitions[:n], es.et_deexcitations[:n], es.et_eldips
with contextlib.redirect_stdout(io.StringIO()):
    out, X, Y, Z = calc_orb.TD(m, T, grid_step=0.15, nproc=16, deexcitations=D)
print(path.split('/')[-2:], "nY:", sum(len(d) for d in D))
for k in range(len(T)):
    tdm = compute.transition_dipole(out[k], eld[k] if eld is not None else None, es.et_sym[k], T[k])
    if tdm is None:
        print(f"  {es.et_sym[k]:12s} forbidden (restricted triplet)"); continue
    dev = tdm["deviation"]
    print(f"  {k+1:2d} {es.et_sym[k]:12s} f={es.et_oscs[k]:.4f} |mu_log|={np.linalg.norm(eld[k]) if eld is not None else float('nan'):.3f} "
          f"|mu_grid|={np.linalg.norm(tdm['grid']):.3f} dev={dev if dev is None else round(dev,2)} src={tdm['source']}")
