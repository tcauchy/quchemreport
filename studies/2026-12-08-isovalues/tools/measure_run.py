"""Run one report with the frozen code and measure, for every 3D picture drawn with iso-surfaces
(MO, NTO, EDD, transition density, Fukui f+/f-, dual descriptor), what other iso-value rules
would give. Read-only for the code: the drawing functions are wrapped from here, as
tests/snapshot_run.py does.

usage: python measure_run.py CONFIG.yaml|CASE RUN_DIR LABEL

Written in RUN_DIR: measures.jsonl (one line per picture), the report in RUN_DIR/output.

Measured on the FULL grid (the data passed to the drawing function, before the reduction of
output.image_grid_reduction), with weights w = f^2 for the orbitals (MO, NTO) and w = |f| for
the density-like quantities:
- max of each sign;
- "current": the iso-values the code really used (iso_values, on the reduced grid of the
  picture: share of the sum of the values of each sign, 20 % MO/NTO, 30 % others);
- share of w enclosed (|f| >= c, both signs) for fixed candidates c;
- common iso-value (one +/-c for both signs) enclosing 50/70/80/90 % of w;
- per-sign iso-values enclosing the same shares of the w of each sign (to show the inflation of
  the weaker sign when the signs are treated separately);
- share of w of each sign enclosed at the common iso-value.
"""
import inspect
import json
import os
import sys

config_path, run_dir, label = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
ROOT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "code")
sys.path.insert(0, ROOT)
os.makedirs(run_dir, exist_ok=True)

import numpy as np  # noqa: E402

import quchemreport.execution_engine.engine as engine  # noqa: E402
from quchemreport.config.yaml_loader import load_yaml_config  # noqa: E402
from quchemreport.visualization_engine import excited_states, reactivity, wavefunction  # noqa: E402

FIXED = {"orbital": [0.01, 0.02, 0.03, 0.04, 0.05, 0.08],
         "density": [0.0005, 0.001, 0.0025, 0.005, 0.01]}
SHARES = [0.5, 0.7, 0.8, 0.9]
OUT = open(os.path.join(run_dir, "measures.jsonl"), "w")
_current = []          # iso-values returned by iso_values, in call order (filled by _iso)
_natoms = {}


def _iso_at_share(absvals, weights, share):
    """|f| value c such that the points with |f| >= c hold `share` of the weights."""
    if absvals.size == 0 or weights.sum() == 0:
        return None
    order = np.argsort(absvals)[::-1]
    c = np.cumsum(weights[order]) / weights.sum()
    return float(absvals[order][min(np.searchsorted(c, share), len(c) - 1)])


def measure(kind, name, f):
    f = np.asarray(f, dtype=float).ravel()
    family = "orbital" if kind in ("MO", "NTO") else "density"
    w = f**2 if family == "orbital" else np.abs(f)
    a = np.abs(f)
    pos, neg = f > 0, f < 0
    rec = {"case": label, "kind": kind, "picture": name, "family": family, "npoints": int(f.size),
           "natoms": _natoms.get("n"),
           "max_pos": float(f.max()) if pos.any() else None,
           "max_neg": float(-f.min()) if neg.any() else None,
           "w_share_pos": float(w[pos].sum() / w.sum()) if w.sum() else None}
    rec["fixed"] = {str(c): {"share": float(w[a >= c].sum() / w.sum()) if w.sum() else None,
                             "empty_pos": not (f >= c).any(), "empty_neg": not (f <= -c).any()}
                    for c in FIXED[family]}
    rec["common"] = {}
    rec["per_sign"] = {}
    for s in SHARES:
        c = _iso_at_share(a, w, s)
        rec["common"][str(s)] = {
            "iso": c,
            "share_pos_inside": float(w[pos & (a >= c)].sum() / w[pos].sum()) if c is not None and pos.any() else None,
            "share_neg_inside": float(w[neg & (a >= c)].sum() / w[neg].sum()) if c is not None and neg.any() else None}
        rec["per_sign"][str(s)] = {"pos": _iso_at_share(a[pos], w[pos], s), "neg": _iso_at_share(a[neg], w[neg], s)}
    return rec


def _iso(original):
    def iso_values(data, IsoContourPercent=30):
        cut = original(data, IsoContourPercent=IsoContourPercent)
        _current.append((IsoContourPercent, cut))
        return cut
    return iso_values


def _wrap(module, fname, kind_of):
    original = getattr(module, fname)
    signature = inspect.signature(original)

    def wrapper(*args, **kwargs):
        # reduction=k is a keyword of the _reduced_grid decorator, not of the drawing function
        bound = signature.bind_partial(*args, **{k: v for k, v in kwargs.items() if k != "reduction"})
        data = bound.arguments["data"]
        names = bound.arguments.get("file_names") or [bound.arguments.get("file_name")]
        series = list(data) if fname in ("viz_MO", "viz_EDD", "viz_transition_density") else [data]
        start = len(_current)
        result = original(*args, **kwargs)
        cuts = _current[start:]
        for i, f in enumerate(series):
            name = os.path.basename(names[i]) if i < len(names) and names[i] else f"{fname}_{i}"
            rec = measure(kind_of(name), name, f)
            if i < len(cuts):
                pct, (cp, cn) = cuts[i]
                rec["current"] = {"percent_of_sum": pct, "pos": None if cp is None else float(cp),
                                  "neg": None if cn is None else float(-cn)}
            OUT.write(json.dumps(rec) + "\n")
            OUT.flush()
        return result
    setattr(module, fname, wrapper)


for module in (wavefunction, excited_states, reactivity):
    module.iso_values = _iso(module.iso_values)
_wrap(wavefunction, "viz_MO", lambda n: "NTO" if "NTO" in n else "MO")
_wrap(excited_states, "viz_EDD", lambda n: "EDD")
_wrap(excited_states, "viz_transition_density", lambda n: "transition_density")
_wrap(reactivity, "viz_fukui_function", lambda n: "fukui")
_wrap(reactivity, "viz_dual_descriptor", lambda n: "dual_descriptor")

_compute = engine.compute_data


def compute_data(list_data_models, *args, **kwargs):
    _natoms["n"] = len(list_data_models[0].molecule.atoms_Z)
    return _compute(list_data_models, *args, **kwargs)


engine.compute_data = compute_data

if not os.path.isfile(config_path):          # a case name of make_config.py
    import yaml
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from make_config import build
    cfg = build(sys.argv[1])
    config_path = os.path.join(run_dir, "report.yaml")
    with open(config_path, "w") as fd:
        yaml.safe_dump(cfg, fd, sort_keys=False)
config = load_yaml_config(config_path)
config.output.output_path = os.path.join(run_dir, "output")
engine.run(config)
OUT.close()
