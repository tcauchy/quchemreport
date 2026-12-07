"""O2 T3 (zero transition density in Gaussian, not in ORCA), 08/12/2026. Run from the repository
root with the environment of the reports (xvfb not needed).

For each program: the amplitudes of state 3 as read by cclib (to compare with the log text),
the p character of the beta orbitals around the HOMO along the molecular axis and the two
perpendicular directions, and on one grid the products phi_i phi_a of each configuration and the
transition density sum c phi_i phi_a (max |value|, and the overlap integral of the two products)."""
import os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from load import load
from quchemreport.data_enrichment import qmckl_backend

STEP = 0.15
for path, solver in ((("gaussian/o2/TD.log", "gaussian"), ("orca6/o2/TD.out", "orca")) if len(sys.argv) < 2 else [sys.argv[1:3]]):
    m = load(path, solver)
    print(f"\n===== {path}")
    es = m.results.excited_states
    for k in range(4):
        print(f"state {k+1}: E = {es.et_energies[k]}  f = {es.et_oscs[k]}  amplitudes (cclib, 0-based) = {es.et_transitions[k]}")
    coords = np.asarray(m.results.geometry.elements_3D_coords[-1] if np.ndim(m.results.geometry.elements_3D_coords) == 3
                        else m.results.geometry.elements_3D_coords, dtype=float)
    axis = coords[1] - coords[0]; axis /= np.linalg.norm(axis)
    print("geometry (A):", coords.round(4).tolist(), " axis:", axis.round(4))
    names = m.comp_details.general.ao_names
    C = np.asarray(m.results.wavefunction.MO_coefs[1], dtype=float)   # beta
    E = np.asarray(m.results.wavefunction.MO_energies[1], dtype=float)
    homo = m.results.wavefunction.homo_indexes[1]
    print("beta HOMO index (0-based):", homo)
    # p character per Cartesian direction (sum of squared coefficients of the p AOs)
    pdir = {d: [i for i, n in enumerate(names) if re.search(r"P" + d.upper() + r"$|p" + d + r"$|_P" + d.upper(), n)] for d in "xyz"}
    for mo in range(max(0, homo - 3), homo + 4):
        w = {d: float((C[mo, idx] ** 2).sum()) for d, idx in pdir.items()}
        print(f"  beta MO {mo} (E {E[mo]:.4f}): p weight x {w['x']:.3f} y {w['y']:.3f} z {w['z']:.3f}")
    wf = qmckl_backend.Wavefunction(m, nproc=4)
    X, Y, Z = wf.grid(STEP)
    state = es.et_transitions[2]
    mos = sorted({i for (i, s), _, _ in state} | {a for _, (a, s), _ in state})
    grids = dict(zip(mos, wf.orbitals(C[mos], X, Y, Z)))
    products = [(i, a, c, grids[i] * grids[a]) for (i, _), (a, _), c in state]
    for i, a, c, p in products:
        print(f"  product {i}x{a}: max |phi_i phi_a| = {np.abs(p).max():.3e}, coefficient {c:+.5f}")
    if len(products) == 2:
        p1, p2 = products[0][3], products[1][3]
        print(f"  overlap <p1|p2>/(|p1||p2|) = {(p1*p2).sum()/np.sqrt((p1*p1).sum()*(p2*p2).sum()):+.6f}")
    rho = sum(c * p for _, _, c, p in products)
    print(f"  transition density sum c phi_i phi_a: max |rho| = {np.abs(rho).max():.3e}")
