"""Transition dipoles from the amplitudes and the MO grids vs the dipoles printed by Gaussian."""
import sys, contextlib, io, tempfile
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
from quchemreport.data_enrichment import calc_orb

path = sys.argv[1]; step = float(sys.argv[2]) if len(sys.argv) > 2 else 0.15
with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
    m = [logfile_to_obj(s) for s in split_logfile(path, "gaussian", tmp)][-1]
es = m.results.excited_states
T, dips, oscs = es.et_transitions, np.array(es.et_eldips), es.et_oscs
mos = sorted({sub[k][0] for t in T for sub in t for k in (0, 1)})
with contextlib.redirect_stdout(io.StringIO()):
    grids, X, Y, Z = calc_orb.MO(m, mos, spin="alpha", grid_step=step, nproc=16)
d3r = (X[1,0,0]-X[0,0,0])*(Y[0,1,0]-Y[0,0,0])*(Z[0,0,1]-Z[0,0,0])
phi = dict(zip(mos, grids)); R = np.stack([X, Y, Z])
print("norm check", [round(float(np.sum(phi[o]**2)*d3r), 4) for o in mos[:3]])
def first_moment(rho):
    return np.array([np.sum(rho * R[c]) * d3r for c in range(3)])
print(f"{'st':>3} {'f':>7} {'Gaussian mu (au)':>26} {'sqrt2*Sum c <i|r|a>':>26} {'|mu| ratio':>9} {'angle OVDIP':>11} {'angle c2':>8}")
for k, t in enumerate(T[:10]):
    rho_T = sum(np.sqrt(2) * c * phi[i] * phi[a] for (i, _), (a, _), c in t)
    rho_c2 = sum(c**2 * phi[i] * phi[a] for (i, _), (a, _), c in t)
    mu = -first_moment(rho_T)            # electrons: charge -1
    # current OVDIP arrow: barycentre(-) -> barycentre(+) of rho_c2 (calc_orb.TD)
    P, N = rho_c2 > 0, rho_c2 < 0
    bp = np.array([np.sum(rho_c2[P]*R[c][P]) / np.sum(rho_c2[P]) for c in range(3)])
    bn = np.array([np.sum(rho_c2[N]*R[c][N]) / np.sum(rho_c2[N]) for c in range(3)])
    ov = bp - bn
    g = dips[k]
    def ang(u, v):
        if np.linalg.norm(u) < 1e-3 or np.linalg.norm(v) < 1e-3: return float("nan")
        return np.degrees(np.arccos(min(1, abs(u @ v) / np.linalg.norm(u) / np.linalg.norm(v))))
    ratio = np.linalg.norm(mu) / np.linalg.norm(g) if np.linalg.norm(g) > 1e-3 else float("nan")
    c2mu = first_moment(rho_c2)
    print(f"{k+1:>3} {oscs[k]:7.4f} {np.array2string(g, precision=3, suppress_small=True):>26} "
          f"{np.array2string(mu, precision=3, suppress_small=True):>26} {ratio:9.3f} {ang(ov, g):11.1f} {ang(c2mu, g):8.1f}"
          f"  |bp-bn|={np.linalg.norm(ov):.2f} bohr  confs={len(t)}")
