"""EDD from the default-printed log (diagonal = drawn until 27/11, exact = new) vs exact EDD from the full log."""
import sys, contextlib, io, tempfile
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
from quchemreport.data_enrichment import calc_orb, qmckl_backend
def load(p):
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        return [logfile_to_obj(s) for s in split_logfile(p, "gaussian", tmp)][-1]
dflt, full = load(sys.argv[1]), load(sys.argv[2])
wf = qmckl_backend.Wavefunction(dflt, nproc=16); X, Y, Z = wf.grid(0.15); d3r = 0.15 ** 3
def ct(rho):
    P, N = rho > 0, rho < 0
    bp = np.array([(rho[P] * g[P]).sum() for g in (X, Y, Z)]) / rho[P].sum()
    bn = np.array([(rho[N] * g[N]).sum() for g in (X, Y, Z)]) / rho[N].sum()
    return np.linalg.norm(bp - bn) * 52.9177
def diag(m, t):
    C = np.asarray(m.results.wavefunction.MO_coefs[0]); rho = np.zeros(X.shape)
    for (i, _), (a, _), c in t:
        g = wf.orbitals(C[[i, a]], X, Y, Z); rho += c * c * (g[1] ** 2 - g[0] ** 2)
    return rho
ex = lambda m, k: calc_orb.difference_density(m, m.results.excited_states.et_transitions[k], m.results.excited_states.et_deexcitations[k], X, 0.15, 16)
print("st  f       d_CT (pm): diag(default) / exact(default) / exact(full)   map diff vs full: diag / exact(default)   n printed")
for k in range(10):
    t = dflt.results.excited_states.et_transitions[k]
    a, b, c = diag(dflt, t), ex(dflt, k), ex(full, k)
    r = lambda u: np.linalg.norm(u - c) / np.linalg.norm(c)
    print(f"{k+1:>2} {dflt.results.excited_states.et_oscs[k]:6.4f}   {ct(a):6.1f} / {ct(b):6.1f} / {ct(c):6.1f}                          {r(a):5.2f} / {r(b):5.2f}          {len(t)}")
