"""Transition dipoles from X and Y amplitudes read in a Gaussian log (IOp(9/40=4)) vs the printed dipoles,
and directions of the overlap-density arrows (OVDIP: sum c^2 phi_i phi_a, barycentres) currently drawn."""
import sys, re, contextlib, io, tempfile
import numpy as np
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
from quchemreport.data_enrichment import calc_orb

path = sys.argv[1]; step = float(sys.argv[2]) if len(sys.argv) > 2 else 0.15
nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 10
with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
    m = [logfile_to_obj(s) for s in split_logfile(path, "gaussian", tmp)][-1]
dips = np.array(m.results.excited_states.et_eldips); oscs = m.results.excited_states.et_oscs
# X (->) and Y (<-) amplitudes of each state, 0-based MO indices
states, cur = [], None
for line in open(path):
    if line.startswith(" Excited State"):
        cur = {"X": [], "Y": []}; states.append(cur)
    elif cur is not None and re.match(r"^\s+\d+\s*(->|<-)\s*\d+\s+-?\d", line):
        a = re.match(r"^\s+(\d+)\s*(->|<-)\s*(\d+)\s+(-?\d+\.\d+)", line)
        i, arrow, j, c = int(a[1]) - 1, a[2], int(a[3]) - 1, float(a[4])
        cur["X" if arrow == "->" else "Y"].append((i, j, c))   # Y: "i <- a" printed as occ <- virt
    elif cur is not None and line.strip() == "":
        pass
states = states[:len(dips)]
mos = sorted({x for s in states[:nmax] for kind in "XY" for i, j, c in s[kind] for x in (i, j)})
with contextlib.redirect_stdout(io.StringIO()):
    grids, X, Y, Z = calc_orb.MO(m, mos, spin="alpha", grid_step=step, nproc=16)
d3r = (X[1,0,0]-X[0,0,0])*(Y[0,1,0]-Y[0,0,0])*(Z[0,0,1]-Z[0,0,0])
phi = dict(zip(mos, grids)); R = np.stack([X, Y, Z])
fm = lambda rho: np.array([np.sum(rho * R[c]) * d3r for c in range(3)])
def ang(u, v):
    if np.linalg.norm(u) < 1e-3 or np.linalg.norm(v) < 1e-3: return float("nan")
    return np.degrees(np.arccos(min(1, abs(u @ v) / np.linalg.norm(u) / np.linalg.norm(v))))
print("state  f      |mu_G|  ratio(X)  ratio(X+Y) ang(X+Y)  ang(OVDIP)  nX nY  sumX2-Y2  X>0.1")
for k, s in enumerate(states[:nmax]):
    pair = {}
    for kind, sign in (("X", 1), ("Y", 1)):
        for i, j, c in s[kind]:
            pair.setdefault((i, j), [0.0, 0.0])[0 if kind == "X" else 1] += c
    rhoX = sum(np.sqrt(2) * x * phi[i] * phi[j] for (i, j), (x, y) in pair.items())
    rhoXY = sum(np.sqrt(2) * (x + y) * phi[i] * phi[j] for (i, j), (x, y) in pair.items())
    # OVDIP as drawn: printed amplitudes above 0.1 only (default print), c^2 phi_i phi_a
    big = [(i, j, c) for i, j, c in s["X"] if abs(c) >= 0.1]
    rho_c2 = sum(c**2 * phi[i] * phi[j] for i, j, c in big)
    g = dips[k]; muX, muXY, ov = -fm(rhoX), -fm(rhoXY), fm(rho_c2)
    n = np.linalg.norm(g)
    r = lambda u: np.linalg.norm(u) / n if n > 1e-3 else float("nan")
    norm = sum(x*x - y*y for x, y in pair.values())
    print(f"{k+1:>5} {oscs[k]:6.4f} {n:7.3f} {r(muX):9.3f} {r(muXY):10.3f} {ang(muXY, g):8.1f} {ang(ov, g):10.1f}"
          f"  {len(s['X']):>3} {len(s['Y']):>3} {norm:8.3f}  {len(big)}")
