"""Completeness commit 2, point 1 (14/12/2026, approved by Thomas Cauchy: "ok for the tests of point 1"): do the
NTO follow the 1e-3 threshold (like EDD, Lambda, d_CT, norm) or the 1e-4 one (like the transition density)?

Same 7 Gaussian full TD-DFT logs printed with IOp(9/40=4) as compare_cut.py (reference). The report's own
nto.build_nto_pairs (X + Y, max_pairs 2, min_weight 0.01 as example.yaml) with all the printed amplitudes and
with X and Y truncated to |c| > 0.001 (IOp(9/40=3)) and > 0.1 (default) as printed. Per state: weight of the
first two pairs, and |overlap| of the hole and electron of pair 1 with the reference ones, computed in the MO
basis of the log (orthonormal: the AO coefficients are solved back to MO coordinates).

Run from a QuChemReport checkout: python compare_nto.py <case> <all-printed log>  -> one JSON line per state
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
from quchemreport.data_enrichment.nto import build_nto_pairs  # noqa: E402

CUTS = {"cut3": 1e-3, "cut1": 0.1}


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


def mo_coordinates(vector, coefficients):
    """MO coordinates u of an AO vector h = sum_k u_k C[k] (C: MOs x AOs)."""
    u, *_ = np.linalg.lstsq(coefficients.T, vector, rcond=None)
    return u / np.linalg.norm(u)


def overlap(a, b, coefficients):
    return float(abs(np.dot(mo_coordinates(a, coefficients), mo_coordinates(b, coefficients))))


def main(case, path):
    log = load(path)
    es, wf = log.results.excited_states, log.results.wavefunction
    X = es.et_transitions
    Y = es.et_deexcitations or [[] for _ in X]
    restricted = all(t[0][1] == 0 for s in X for t in s)
    coefficients = [np.asarray(c, dtype=float) for c in wf.MO_coefs]
    for k in range(len(X)):
        ref, _ = build_nto_pairs(X[k], wf.MO_coefs, wf.homo_indexes, 2, 0.01, Y[k])
        row = {"case": case, "state": k + 1, "sym": es.et_sym[k] if es.et_sym else None,
               "ref_weights": [p.weight for p in ref], "ref_spins": [p.spin for p in ref]}
        for name, cut in CUTS.items():
            pairs, _ = build_nto_pairs(truncate(X[k], cut, restricted), wf.MO_coefs, wf.homo_indexes, 2, 0.01,
                                       truncate(Y[k], cut, restricted))
            row[f"{name}_weights"] = [p.weight for p in pairs]
            if pairs and ref:
                c = coefficients[1 if pairs[0].spin == "beta" and len(coefficients) > 1 else 0]
                row[f"{name}_same_spin"] = pairs[0].spin == ref[0].spin
                row[f"{name}_hole_overlap"] = overlap(pairs[0].hole, ref[0].hole, c)
                row[f"{name}_electron_overlap"] = overlap(pairs[0].electron, ref[0].electron, c)
        print("ROW " + json.dumps(row), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
