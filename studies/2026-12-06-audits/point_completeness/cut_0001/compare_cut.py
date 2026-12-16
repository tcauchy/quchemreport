"""Completeness point, commit 2 (14/12/2026, approved by Thomas Cauchy: "yes, run the measurement at 0.001").

Question: is IOp(9/40=3) (Gaussian prints |X|, |Y| > 0.001) enough for the transition density, or is
IOp(9/40=4) (> 0.0001) needed? For each Gaussian full TD-DFT log printed with IOp(9/40=4) (the reference,
as in point 2b part 2, studies/2026-12-08-amplitude-completeness), the report's own ES_densities with:
- all the printed amplitudes (reference);
- X and Y truncated to |c| > 0.001 as printed (IOp(9/40=3));
- X and Y truncated to |c| > 0.1 as printed (default printing, for comparison with part 2);
same orbitals, grid step 0.15 bohr as in part 2. Gaussian applies the cutoff to the printed amplitude,
which cclib multiplies by sqrt(2) for a restricted calculation (point 2b, h2co S4).

Run from a QuChemReport checkout (example.yaml, package):
  python compare_cut.py <case> <all-printed log>   -> one JSON line per state
"""
import contextlib
import io
import json
import os
import sys
import tempfile

import numpy as np
import yaml

# ES_densities returns ExcitedStateDensities objects since 08/12/2026 (audit point E2).

sys.path.insert(0, os.getcwd())
from quchemreport.config.config import Config  # noqa: E402
from quchemreport.parser_engine.scanlog import process_logfile_list  # noqa: E402
from quchemreport.data_enrichment.transition_densities import ES_densities  # noqa: E402

STEP = 0.15
CUTS = {"cut3": 1e-3, "cut1": 0.1}
NPROC = int(os.environ.get("NPROC", 4))


def load(path):
    with open("example.yaml") as fd:
        cfg = yaml.safe_load(fd)
    cfg["logfiles"] = [dict(path=path, type="td", reference=True)]
    cfg["program"] = "gaussian"
    with contextlib.redirect_stdout(io.StringIO()):
        _, models = process_logfile_list(Config(**cfg), log_storage_path=tempfile.mkdtemp())
    return models[0]


def truncate(amplitudes, cut, restricted):
    threshold = cut * (np.sqrt(2.0) if restricted else 1.0)
    return [t for t in amplitudes if np.isfinite(t[2]) and abs(t[2]) > threshold]


def rel_l2(approx, exact):
    n = float(np.sqrt(np.sum(exact * exact)))
    return float(np.sqrt(np.sum((approx - exact) ** 2))) / n if n > 0 else None


def main(case, path):
    full = load(path)
    es = full.results.excited_states
    X = es.et_transitions
    Y = es.et_deexcitations or [[] for _ in X]
    restricted = all(t[0][1] == 0 for s in X for t in s)
    scale = np.sqrt(2.0) if restricted else 1.0
    ref, *_ = ES_densities(full, X, grid_step=STEP, nproc=NPROC, deexcitations=Y)
    runs = {}
    for name, cut in CUTS.items():
        Xt = [truncate(s, cut, restricted) for s in X]
        Yt = [truncate(s, cut, restricted) for s in Y]
        out, *_ = ES_densities(full, Xt, grid_step=STEP, nproc=NPROC, deexcitations=Yt)
        runs[name] = (Xt, Yt, out)
    log_max = max((float(np.max(np.abs(o.transition_density))) for o in ref if o and o.transition_density is not None), default=0.0)
    for k, f in enumerate(ref):
        row = {"case": case, "state": k + 1, "sym": es.et_sym[k] if es.et_sym else None,
               "smallest_printed": float(min(abs(c) for _, _, c in X[k] + Y[k]) / scale) if X[k] else None,
               "n_x": len(X[k]), "n_y": len(Y[k]),
               "x2_all": float(sum(c * c for _, _, c in X[k])), "y2_all": float(sum(c * c for _, _, c in Y[k])),
               "lambda_all": f.lambda_index if f else None, "dct_all_pm": float(f.d_ct_pm) if f else None}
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
                    row[f"{name}_rhoT_max_err_over_log"] = (float(np.max(np.abs(t.transition_density - f.transition_density))) / log_max
                                                            if log_max else None)
        if f and f.transition_density is not None:
            row["rhoT_max_over_log"] = float(np.max(np.abs(f.transition_density))) / log_max if log_max else None
        print("ROW " + json.dumps(row), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
