"""Point 2b, part 2: error of the excited-state pictures built from the amplitudes printed by
default, against the same state with every amplitude (08/12/2026, approved by Thomas Cauchy).

For one log with every amplitude printed (ORCA tprint 1e-6, Gaussian IOp(9/40=4)):
- truncation to what the program prints by default: Gaussian |X| and |Y| > 0.1 as printed
  (0.1 sqrt(2) on cclib's values for a restricted calculation), ORCA TDA weight
  c^2 > 0.01; checked against the log of the same job printed by default (same start, same
  orbitals) when given: same configurations, same amplitudes up to the sign of the state;
- the report's own ES_densities (data_enrichment.transition_densities) with the truncated and
  with all the amplitudes, on the same orbitals and grid (step 0.15 bohr instead of the report's
  0.075, for the memory of camphor and ferrocene; relative differences do not need the finer grid);
- per state: sum X^2 of the truncated set (what the completeness warning sees), of all the
  amplitudes, relative L2 error of the density difference (EDD) and of the transition density,
  d_CT (pm) both ways, max |rho_T| against the largest of the log (zero-by-symmetry states).

Run from the repository root:
  python compare.py <case> <all-printed log> <program> [<default log>]   -> one JSON line per state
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

STEP = 0.15
PRINT_MIN_ABS = 0.1          # Gaussian default printing: |X|, |Y| > 0.1
PRINT_MIN_WEIGHT = 0.01      # ORCA default (tprint 0.01): c^2 > 0.01


def load(path, program):
    with open("example.yaml") as fd:
        cfg = yaml.safe_load(fd)
    cfg["logfiles"] = [dict(path=path, type="td", reference=True)]
    cfg["program"] = program
    config = Config(**cfg)
    with contextlib.redirect_stdout(io.StringIO()):
        _, models = process_logfile_list(config, log_storage_path=tempfile.mkdtemp())
    return models[0]


def printed_by_default(amplitudes, program, restricted):
    """Gaussian applies 0.1 to the printed amplitude, which cclib multiplies by sqrt(2) for a
    restricted calculation (h2co S4: 5->11 printed 0.07329 with IOp(9/40=4), 0.1036 in cclib,
    not printed by default)."""
    if program == "orca":
        return [t for t in amplitudes if np.isfinite(t[2]) and t[2] * t[2] > PRINT_MIN_WEIGHT]
    threshold = PRINT_MIN_ABS * (np.sqrt(2.0) if restricted else 1.0)
    return [t for t in amplitudes if np.isfinite(t[2]) and abs(t[2]) > threshold]


def key(t):
    return (tuple(t[0]), tuple(t[1]))


def check_truncation(trunc, default):
    """Configurations missing / extra in the simulated truncation and the largest amplitude
    difference (up to the overall sign of the state) against the real default log."""
    a = {key(t): t[2] for t in trunc}
    b = {key(t): t[2] for t in default}
    common = set(a) & set(b)
    if not common:
        return {"missing": len(b), "extra": len(a), "max_diff": None}
    sign = 1.0 if sum(a[k] * b[k] for k in common) >= 0 else -1.0
    return {"missing": len(set(b) - set(a)), "extra": len(set(a) - set(b)),
            "max_diff": max(abs(sign * a[k] - b[k]) for k in common)}


def rel_l2(approx, exact):
    n = float(np.sqrt(np.sum(exact * exact)))
    return float(np.sqrt(np.sum((approx - exact) ** 2))) / n if n > 0 else None


def main(case, all_path, program, default_path=None):
    full = load(all_path, program)
    es = full.results.excited_states
    X, Y = es.et_transitions, (es.et_deexcitations or [[] for _ in es.et_transitions])
    restricted = all(t[0][1] == 0 for s in X for t in s)
    Xt = [printed_by_default(s, program, restricted) for s in X]
    Yt = [printed_by_default(s, program, restricted) for s in Y]
    checks = [None] * len(X)
    if default_path:
        d = load(default_path, program)
        de = d.results.excited_states
        e_full = np.asarray(full.results.wavefunction.MO_energies[0], dtype=float)
        e_def = np.asarray(d.results.wavefunction.MO_energies[0], dtype=float)
        same_mo = e_full.shape == e_def.shape and np.allclose(e_full, e_def, atol=1e-5)
        dY = de.et_deexcitations or [[] for _ in de.et_transitions]
        for k in range(min(len(X), len(de.et_transitions))):
            checks[k] = {"X": check_truncation(Xt[k], de.et_transitions[k]),
                         "Y": check_truncation(Yt[k], dY[k]) if (Yt[k] or dY[k]) else None,
                         "same_MO_energies": bool(same_mo),
                         "dE_cm-1": abs(float(es.et_energies[k]) - float(de.et_energies[k]))}
    out_t, *_ = ES_densities(full, Xt, grid_step=STEP, nproc=int(os.environ.get("NPROC", 4)), deexcitations=Yt)
    out_f, *_ = ES_densities(full, X, grid_step=STEP, nproc=int(os.environ.get("NPROC", 4)), deexcitations=Y)
    # Full TD-DFT with de-excitations: which truncation makes the error, X (what the completeness
    # warning sums) or Y (the default log prints almost none)? Truncated X with every Y, and
    # every X with the printed Y.
    has_y = any(Y)
    if has_y:
        out_xt, *_ = ES_densities(full, Xt, grid_step=STEP, nproc=int(os.environ.get("NPROC", 4)), deexcitations=Y)
        out_yt, *_ = ES_densities(full, X, grid_step=STEP, nproc=int(os.environ.get("NPROC", 4)), deexcitations=Yt)
    rho_max = [float(np.max(np.abs(o[3]))) if o and o[3] is not None else 0.0 for o in out_f]
    log_max = max(rho_max) if rho_max else 0.0
    for k, (t, f) in enumerate(zip(out_t, out_f)):
        row = {"case": case, "program": program, "state": k + 1,
               "sym": es.et_sym[k] if es.et_sym and k < len(es.et_sym) else None,
               "x2_printed": float(sum(c * c for _, _, c in Xt[k])),
               "x2_all": float(sum(c * c for _, _, c in X[k] if np.isfinite(c))),
               "y2_all": float(sum(c * c for _, _, c in Y[k])) if Y[k] else 0.0,
               "n_printed": len(Xt[k]), "n_all": len(X[k]), "check": checks[k]}
        if t and f:
            row.update({
                "edd_rel_l2": rel_l2(t[0], f[0]),
                "dct_printed_pm": float(t[2][0]), "dct_all_pm": float(f[2][0]),
                "qct_printed": float(t[2][1]), "qct_all": float(f[2][1]),
                "lambda_printed": t[1], "lambda_all": f[1],
            })
            if t[3] is not None and f[3] is not None:
                row.update({
                    "rhoT_rel_l2": rel_l2(t[3], f[3]),
                    "rhoT_max_all": rho_max[k], "rhoT_max_printed": float(np.max(np.abs(t[3]))),
                    "rhoT_max_all_over_log": rho_max[k] / log_max if log_max else None,
                    "rhoT_max_err_over_log": float(np.max(np.abs(t[3] - f[3]))) / log_max if log_max else None,
                })
            if has_y and out_xt[k] and out_yt[k]:
                row.update({
                    "y2_printed": float(sum(c * c for _, _, c in Yt[k])),
                    "edd_rel_l2_Xcut_Yall": rel_l2(out_xt[k][0], f[0]),
                    "edd_rel_l2_Xall_Ycut": rel_l2(out_yt[k][0], f[0]),
                    "rhoT_rel_l2_Xcut_Yall": rel_l2(out_xt[k][3], f[3]) if f[3] is not None else None,
                    "rhoT_rel_l2_Xall_Ycut": rel_l2(out_yt[k][3], f[3]) if f[3] is not None else None,
                })
        print("ROW " + json.dumps(row), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
