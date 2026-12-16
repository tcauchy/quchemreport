"""Point TDA / ORCA (14/12/2026, approved by Thomas Cauchy: "yes, run the TDA and ORCA measurement").

For one log with every amplitude printed (ORCA 7.0 TDA tprint 1e-10; Gaussian 09 TDA or full TD-DFT
IOp(9/40=5)), the report's own ES_densities and nto.build_nto_pairs with all the printed amplitudes
(reference) and with X (and Y) truncated as the program prints them: |c| > 0.1 (Gaussian default; ORCA
default tprint 0.01 on the weight c^2), > 1e-3 (IOp(9/40=3); ORCA tprint 1e-6), > 1e-4 (IOp(9/40=4);
ORCA tprint 1e-8). Gaussian applies the cutoff to the printed amplitude, which cclib multiplies by
sqrt(2) for a restricted calculation; ORCA prints c itself. Same orbitals, grid 0.15 bohr (as the
studies of 08/12 and 14/12). Per state: relative L2 error of the transition density and of the density
difference, Lambda, d_CT, norm, NTO weight and overlaps of pair 1.

Run from a QuChemReport checkout: python compare_tda.py <case> <log> <gaussian|orca> -> one JSON line per state
"""
import contextlib
import io
import json
import os
import sys
import tempfile

import numpy as np
import yaml

sys.path.insert(0, os.getcwd())
from quchemreport.config.config import Config  # noqa: E402
from quchemreport.parser_engine.scanlog import process_logfile_list  # noqa: E402
from quchemreport.data_enrichment.transition_densities import ES_densities  # noqa: E402
from quchemreport.data_enrichment.nto import build_nto_pairs  # noqa: E402

STEP = 0.15
CUTS = {"cut1": 0.1, "cut3": 1e-3, "cut4": 1e-4}
NPROC = int(os.environ.get("NPROC", 4))


def load(path, program):
    with open("example.yaml") as fd:
        cfg = yaml.safe_load(fd)
    cfg["logfiles"] = [dict(path=path, type="td", reference=True)]
    cfg["program"] = program
    with contextlib.redirect_stdout(io.StringIO()):
        _, models = process_logfile_list(Config(**cfg), log_storage_path=tempfile.mkdtemp())
    return models[0]


def rel_l2(approx, exact):
    n = float(np.sqrt(np.sum(exact * exact)))
    return float(np.sqrt(np.sum((approx - exact) ** 2))) / n if n > 0 else None


def mo_coordinates(vector, coefficients):
    u, *_ = np.linalg.lstsq(coefficients.T, vector, rcond=None)
    return u / np.linalg.norm(u)


def main(case, path, program):
    log = load(path, program)
    es, wf = log.results.excited_states, log.results.wavefunction
    X = es.et_transitions
    Y = es.et_deexcitations or [[] for _ in X]
    restricted = all(t[0][1] == 0 for s in X for t in s)
    scale = np.sqrt(2.0) if (program == "gaussian" and restricted) else 1.0

    def truncate(amplitudes, cut):
        return [t for t in amplitudes if np.isfinite(t[2]) and abs(t[2]) > cut * scale]

    ref, *_ = ES_densities(log, X, grid_step=STEP, nproc=NPROC, deexcitations=Y)
    runs = {}
    for name, cut in CUTS.items():
        Xt, Yt = [truncate(s, cut) for s in X], [truncate(s, cut) for s in Y]
        out, *_ = ES_densities(log, Xt, grid_step=STEP, nproc=NPROC, deexcitations=Yt)
        runs[name] = (Xt, Yt, out)
    log_max = max((float(np.max(np.abs(o.transition_density))) for o in ref if o and o.transition_density is not None),
                  default=0.0)
    coefficients = [np.asarray(c, dtype=float) for c in wf.MO_coefs]
    for k, f in enumerate(ref):
        row = {"case": case, "program": program, "state": k + 1,
               "sym": es.et_sym[k] if es.et_sym else None,
               "smallest_printed": float(min(abs(c) for _, _, c in X[k] + Y[k]) / scale) if X[k] else None,
               "n_x": len(X[k]), "n_y": len(Y[k]),
               "norm_all": float(sum(c * c for _, _, c in X[k]) - sum(c * c for _, _, c in Y[k])),
               "lambda_all": f.lambda_index if f else None, "dct_all_pm": float(f.d_ct_pm) if f else None}
        if f and f.transition_density is not None:
            row["rhoT_max_over_log"] = float(np.max(np.abs(f.transition_density))) / log_max if log_max else None
        try:
            nto_ref, _ = build_nto_pairs(X[k], wf.MO_coefs, wf.homo_indexes, 2, 0.01, Y[k])
        except ValueError as exc:
            nto_ref, row["nto_error"] = [], str(exc)
        row["nto_ref_weights"] = [p.weight for p in nto_ref]
        for name, (Xt, Yt, out) in runs.items():
            t = out[k]
            row[f"{name}_n_x"], row[f"{name}_n_y"] = len(Xt[k]), len(Yt[k])
            row[f"{name}_norm"] = float(sum(c * c for _, _, c in Xt[k]) - sum(c * c for _, _, c in Yt[k]))
            if t and f:
                row[f"{name}_edd_rel_l2"] = rel_l2(t.edd, f.edd)
                row[f"{name}_lambda"] = t.lambda_index
                row[f"{name}_dct_pm"] = float(t.d_ct_pm)
                if t.transition_density is not None and f.transition_density is not None:
                    row[f"{name}_rhoT_rel_l2"] = rel_l2(t.transition_density, f.transition_density)
            if nto_ref and Xt[k]:
                pairs, _ = build_nto_pairs(Xt[k], wf.MO_coefs, wf.homo_indexes, 2, 0.01, Yt[k])
                row[f"{name}_nto_weights"] = [p.weight for p in pairs]
                if pairs:
                    c = coefficients[1 if pairs[0].spin == "beta" and len(coefficients) > 1 else 0]
                    row[f"{name}_hole_overlap"] = float(abs(np.dot(mo_coordinates(pairs[0].hole, c),
                                                                   mo_coordinates(nto_ref[0].hole, c))))
                    row[f"{name}_electron_overlap"] = float(abs(np.dot(mo_coordinates(pairs[0].electron, c),
                                                                       mo_coordinates(nto_ref[0].electron, c))))
        print("ROW " + json.dumps(row), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
