"""Time of lambda_indices on the grid of the report (0.075 bohr), all the states of a log."""
import os, sys, time
sys.path.insert(0, os.getcwd()); sys.path.insert(0, "validation/revue_complete_20261128/point_2b")
from compare import load
from quchemreport.data_enrichment import qmckl_backend
from quchemreport.data_enrichment.transition_densities import lambda_indices, lambda_pairs
from quchemreport.utility_services.parameters import GRID_STEP
case, path, program = sys.argv[1:4]
m = load(path, program); es = m.results.excited_states
Y = es.et_deexcitations or [[] for _ in es.et_transitions]
pairs = [lambda_pairs(t, d) for t, d in zip(es.et_transitions, Y)]
n_orb = len({(k[0][1], k[0][0]) for p in pairs for k in p} | {(k[1][1], k[1][0]) for p in pairs for k in p})
X_, Y_, Z_ = qmckl_backend.Wavefunction(m, nproc=4).grid(GRID_STEP)
t0 = time.time()
lam = lambda_indices(m, es.et_transitions, Y, X_, Y_, Z_, GRID_STEP ** 3, 4)
print(f"{case}: {len(es.et_transitions)} states, {sum(map(len, pairs))} pairs, {n_orb} orbitals, grid {X_.shape}: "
      f"{time.time() - t0:.0f} s; Lambda {[round(v, 3) for v in lam if v is not None]}", flush=True)
