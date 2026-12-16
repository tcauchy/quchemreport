"""EDD: diagonal approximation (|X| >= 0.1, as drawn) vs exact unrelaxed difference density
(attachment - detachment from X X^T + Y Y^T, all amplitudes); d_CT, q_CT and map difference."""
import sys, contextlib, io, tempfile
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
from quchemreport.data_enrichment import calc_orb, qmckl_backend
path = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
    m = [logfile_to_obj(s) for s in split_logfile(path, "gaussian", tmp)][-1]
es = m.results.excited_states
wf = qmckl_backend.Wavefunction(m, nproc=16)
X, Y, Z = wf.grid(0.15); d3r = 0.15 ** 3
C = np.asarray(m.results.wavefunction.MO_coefs[0])
def ct(rho):
    P, N = rho > 0, rho < 0
    q = rho[P].sum() * d3r
    bp = np.array([(rho[P] * g[P]).sum() for g in (X, Y, Z)]) * d3r / q
    bn = np.array([(rho[N] * g[N]).sum() for g in (X, Y, Z)]) * d3r / rho[N].sum() / d3r
    return np.linalg.norm(bp - bn) * 52.9177, q
def diag(t):
    rho = np.zeros(X.shape)
    for (i, _), (a, _), c in calc_orb.edd_amplitudes(t):
        g = wf.orbitals(C[[i, a]], X, Y, Z)
        rho += c * c * (g[1] ** 2 - g[0] ** 2)
    return rho
def exact(t, d):
    occ = sorted({i for (i, _), _, _ in list(t) + list(d)}); vir = sorted({a for _, (a, _), _ in list(t) + list(d)})
    Xm = np.zeros((len(occ), len(vir))); Ym = np.zeros_like(Xm)
    for (i, _), (a, _), c in t: Xm[occ.index(i), vir.index(a)] += c
    for (i, _), (a, _), c in d: Ym[occ.index(i), vir.index(a)] += c
    rho = np.zeros(X.shape)
    for M, idx, sign in ((Xm.T @ Xm + Ym.T @ Ym, vir, 1), (Xm @ Xm.T + Ym @ Ym.T, occ, -1)):
        w, v = np.linalg.eigh(M)
        keep = w > 1e-6 * w.max()
        g = wf.orbitals((v[:, keep].T @ C[idx]), X, Y, Z)
        rho += sign * np.einsum("k,kxyz->xyz", w[keep], g ** 2)
    return rho
print("st  f       dCT diag/exactDefault/exactFull   map diff diag  exactDefault (vs exactFull)")
for k in range(min(n, len(es.et_transitions))):
    t, d = es.et_transitions[k], es.et_deexcitations[k]
    a, b, c = diag(t), exact(t, d), exact(calc_orb.edd_amplitudes(t), [])
    (da, qa), (db, qb), (dc, qc) = ct(a), ct(b), ct(c)
    r = lambda u: np.linalg.norm(u - b) / np.linalg.norm(b)
    print(f"{k+1:>2} {es.et_oscs[k]:6.4f}  {da:6.1f} / {dc:6.1f} / {db:6.1f}             {r(a):5.2f}          {r(c):5.2f}")
