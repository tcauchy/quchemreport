"""ORCA O2 T3: do the two configurations ORCA did not print (5b->8b, 6b->7b) explain the non-zero
transition density? Least-squares amplitudes a, b minimizing |rho + a phi5 phi8 + b phi6 phi7| on the
grid, the residual, and the rotation angles of the pi and pi* pairs around the axis (z)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import load
from quchemreport.data_enrichment import qmckl_backend
m = load("orca6/o2/TD.out", "orca")
C = np.asarray(m.results.wavefunction.MO_coefs[1], dtype=float)
wf = qmckl_backend.Wavefunction(m, nproc=4)
X, Y, Z = wf.grid(0.15)
g = dict(zip([5, 6, 7, 8], wf.orbitals(C[[5, 6, 7, 8]], X, Y, Z)))
state = m.results.excited_states.et_transitions[2]
rho = sum(c * g[i] * g[a] for (i, _), (a, _), c in state)
A = np.stack([(g[5] * g[8]).ravel(), (g[6] * g[7]).ravel()], axis=1)
(a, b), *_ = np.linalg.lstsq(A, -rho.ravel(), rcond=None)
res = rho + a * g[5] * g[8] + b * g[6] * g[7]
printed = sum(c * c for _, _, c in state)
print(f"printed sum of squares {printed:.6f}; missing weight 1 - sum = {1 - printed:.6f}")
print(f"least-squares amplitudes 5b->8b {a:+.5f}, 6b->7b {b:+.5f} (weights {a*a:.5f}, {b*b:.5f}; total {a*a+b*b:.5f})")
print(f"max |rho| printed amplitudes {np.abs(rho).max():.3e}; with the two added {np.abs(res).max():.3e}")
# rotation of each pair around z: angle of the x-like orbital from the p_x / p_y AO weights (sign-free)
names = m.comp_details.general.ao_names
px = [i for i, n in enumerate(names) if n.endswith("PX") or n.endswith("px")]
py = [i for i, n in enumerate(names) if n.endswith("PY") or n.endswith("py")]
for mo in (5, 6, 7, 8):
    wx, wy = (C[mo, px] ** 2).sum(), (C[mo, py] ** 2).sum()
    print(f"MO {mo}: angle from its main axis {np.degrees(np.arctan(np.sqrt(min(wx, wy) / max(wx, wy)))):.1f} deg")
