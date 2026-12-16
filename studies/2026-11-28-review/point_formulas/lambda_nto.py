"""F4 and F6 of point_formulas/FINDINGS.md (08/12/2026, approved by Thomas Cauchy): read only.

F4, Lambda. Peach et al. 2008 eq. 4: Lambda = sum_ia k_ia^2 O_ia / sum_ia k_ia^2, k = X + Y, O_ia = integral
|phi_i| |phi_a|, over ALL the occupied-virtual pairs. The report (transition_densities.ES_densities) sums over
the main pairs only (edd_amplitudes: |X| >= 0.1 on cclib's values). For each state of a log with every amplitude
printed:
  - lambda_report_default: ES_densities on the amplitudes printed by default (what a usual report shows);
  - lambda_report_all: ES_densities on all the amplitudes (main pairs only, by its rule);
  - lambda_main_mine: this script's sum on the same main pairs (check of this implementation: = report_all);
  - lambda_peach: this script's sum on every pair with |k| >= K_MIN (the pairs below carry k^2 < 1e-6 each;
    their total weight is printed).
F6, NTO. Martin 2003 (CIS/TDA) and Plasser et al. 2014 eq. 53 (any method): NTO = SVD of the transition
density matrix, X + Y in full TD-DFT; nto.build_nto_pairs uses X only. Per state and spin: the shares
sigma_k^2 / sum sigma^2 of the first two pairs with X and with X + Y, and |<u_1(X)|u_1(X+Y)>|, |<v_1(X)|v_1(X+Y)>|
(MO basis: orthonormal, so these are the overlaps of the hole and electron NTOs).

Run from the repository root: python lambda_nto.py CASE ALL_LOG PROGRAM > CASE.jsonl   (ROW lines)
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.getcwd())
sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_2b")
from compare import load, printed_by_default  # noqa: E402  (point 2b, checked against the default logs)
from quchemreport.data_enrichment import qmckl_backend  # noqa: E402
from quchemreport.data_enrichment.transition_densities import ES_densities, edd_amplitudes  # noqa: E402

STEP = 0.15
K_MIN = 1e-3
NPROC = int(os.environ.get("NPROC", 4))
CHUNK = 16


def kappa_pairs(X, Y):
    """{((i, s), (a, s)): X + Y} over every pair printed (Y added on the pair of the same orbitals)."""
    k = {}
    for (i, si), (a, sa), c in X:
        if np.isfinite(c):
            k[((i, si), (a, sa))] = k.get(((i, si), (a, sa)), 0.0) + c
    for (i, si), (a, sa), c in Y:
        if np.isfinite(c):
            k[((i, si), (a, sa))] = k.get(((i, si), (a, sa)), 0.0) + c
    return k


def lambda_of(pairs, abs_mo, d3r):
    num = den = 0.0
    for ((i, s), (a, _)), k in pairs.items():
        num += k * k * float(np.sum(abs_mo[(s, i)] * abs_mo[(s, a)], dtype=np.float64)) * d3r
        den += k * k
    return num / den if den > 0 else None


def main(case, path, program):
    model = load(path, program)
    es = model.results.excited_states
    X = es.et_transitions
    Y = es.et_deexcitations or [[] for _ in X]
    restricted = all(t[0][1] == 0 for s in X for t in s)
    Xd = [printed_by_default(s, program, restricted) for s in X]
    Yd = [printed_by_default(s, program, restricted) for s in Y]

    out_default, *_ = ES_densities(model, Xd, grid_step=STEP, nproc=NPROC, deexcitations=Yd)
    out_all, *_ = ES_densities(model, X, grid_step=STEP, nproc=NPROC, deexcitations=Y)

    # |phi| of every orbital of a pair with |k| >= K_MIN, by spin, float32, computed in chunks
    full = [kappa_pairs(X[n], Y[n]) for n in range(len(X))]
    kept = [{p: k for p, k in f.items() if abs(k) >= K_MIN} for f in full]
    needed = sorted({(s, i) for f in kept for ((i, s), (a, _)) in f} | {(s, a) for f in kept for ((i, s), (a, _)) in f})
    wf = qmckl_backend.Wavefunction(model, nproc=NPROC)
    Xg, Yg, Zg = wf.grid(STEP)
    d3r = STEP ** 3
    print(f"# {case}: {len(needed)} orbitals on a grid of {Xg.shape} points", file=sys.stderr, flush=True)
    abs_mo = {}
    coefficients = [np.asarray(c, dtype=float) for c in model.results.wavefunction.MO_coefs]
    for spin in sorted({s for s, _ in needed}):
        idx = [i for s, i in needed if s == spin]
        C = coefficients[min(spin, len(coefficients) - 1)]
        for start in range(0, len(idx), CHUNK):
            part = idx[start:start + CHUNK]
            grids = wf.orbitals(C[part], Xg, Yg, Zg)
            for i, g in zip(part, grids):
                abs_mo[(spin, i)] = np.abs(g).astype(np.float32)

    for n in range(len(X)):
        main_pairs = kappa_pairs(edd_amplitudes(X[n]), [])
        for p in main_pairs:            # Y on the main pairs, as ES_densities does
            for (i, si), (a, sa), c in Y[n]:
                if ((i, si), (a, sa)) == p:
                    main_pairs[p] += c
        row = {"case": case, "program": program, "state": n + 1,
               "sym": es.et_sym[n] if es.et_sym and n < len(es.et_sym) else None,
               "n_pairs_all": len(full[n]), "n_pairs_kept": len(kept[n]), "n_pairs_main": len(main_pairs),
               "k2_below_kmin": float(sum(k * k for p, k in full[n].items() if p not in kept[n])),
               "k2_total": float(sum(k * k for k in full[n].values())),
               "lambda_report_default": out_default[n][1] if out_default[n] else None,
               "lambda_report_all": out_all[n][1] if out_all[n] else None,
               "lambda_main_mine": lambda_of(main_pairs, abs_mo, d3r) if all(
                   (p[0][1], p[0][0]) in abs_mo and (p[1][1], p[1][0]) in abs_mo for p in main_pairs) else None,
               "lambda_peach": lambda_of(kept[n], abs_mo, d3r)}
        # F6: NTO with X and with X + Y, per spin, in the MO basis
        nto = {}
        for spin in sorted({p[0][1] for p in full[n]}):
            occ = sorted({p[0][0] for p in full[n] if p[0][1] == spin})
            vir = sorted({p[1][0] for p in full[n] if p[0][1] == spin})
            mx, my = np.zeros((len(occ), len(vir))), np.zeros((len(occ), len(vir)))
            for (i, si), (a, _), c in X[n]:
                if si == spin and np.isfinite(c):
                    mx[occ.index(i), vir.index(a)] += c
            for (i, si), (a, _), c in Y[n]:
                if si == spin and np.isfinite(c):
                    my[occ.index(i), vir.index(a)] += c
            ux, sx, vxt = np.linalg.svd(mx, full_matrices=False)
            uy, sy, vyt = np.linalg.svd(mx + my, full_matrices=False)
            nto[spin] = {"share_X": (sx[:2] ** 2 / np.sum(sx ** 2)).round(5).tolist(),
                         "share_XplusY": (sy[:2] ** 2 / np.sum(sy ** 2)).round(5).tolist(),
                         "hole_overlap": float(abs(ux[:, 0] @ uy[:, 0])),
                         "electron_overlap": float(abs(vxt[0] @ vyt[0])),
                         "y2_over_x2": float(np.sum(my ** 2) / np.sum(mx ** 2)) if np.sum(mx ** 2) else None}
        row["nto"] = nto
        print("ROW " + json.dumps(row), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:4])
