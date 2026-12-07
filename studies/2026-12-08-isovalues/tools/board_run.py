"""Run one report with the frozen code and, for a selection of 3D pictures, draw them again
under each candidate iso-value rule, for the picture boards (iso-value study, 08/12/2026).

usage: python board_run.py CONFIG.yaml|CASE RUN_DIR LABEL PICTURE [PICTURE ...]
       PICTURE = file name of the report picture, e.g. img-log1-MO-homo.png

Written in RUN_DIR/board: <stem>__<rule>.png (first view only kept by the board) and
board.jsonl (one line per picture and rule: iso-value, share enclosed, fallback used).

Rules (one common +/-c for both signs, except "current"):
- current : the picture of the report as drawn today (share of the sum of each sign, 20 % MO/NTO,
            30 % others, on the reduced grid);
- fixedA  : 0.05 (MO/NTO), 0.0025 (densities);
- A       : min(fixedA, common iso enclosing 50 %);
- fixedB  : 0.03 (MO/NTO), 0.001 (densities);
- B       : min(fixedB, common iso enclosing 70 %);
- T       : Thomas Cauchy's rule (08/12/2026): 0.05 (MO/NTO) kept while it encloses 30-80 % of
            psi^2, 0.0025 (densities) kept while it encloses 15-50 % of |f|; beyond, the common iso
            enclosing the bound. Select rules with the environment variable BOARD_RULES.
Shares: w = f^2 for the orbitals, |f| for the densities, on the data handed to the drawing
function (full grid, except NTO already reduced: see README).
"""
import inspect
import json
import os
import shutil
import sys

config_path, run_dir, label = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
WANTED = set(sys.argv[4:])
ROOT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "code")
sys.path.insert(0, ROOT)
BOARD = os.path.join(run_dir, "board")
os.makedirs(BOARD, exist_ok=True)

import numpy as np  # noqa: E402

import quchemreport.execution_engine.engine as engine  # noqa: E402
from quchemreport.config.yaml_loader import load_yaml_config  # noqa: E402
from quchemreport.visualization_engine import excited_states, reactivity, wavefunction  # noqa: E402
from quchemreport.visualization_engine.scene_3d import iso_values as today_iso  # noqa: E402

# (name, fixed value, floor share, ceiling share): c = fixed, unless it encloses less than the floor
# (then the common iso enclosing the floor) or more than the ceiling (then the iso enclosing the ceiling)
ALL_RULES = {"orbital": [("fixedA", 0.05, None, None), ("A", 0.05, 0.5, None), ("fixedB", 0.03, None, None),
                         ("B", 0.03, 0.7, None), ("T", 0.05, 0.30, 0.80)],
             "density": [("fixedA", 0.0025, None, None), ("A", 0.0025, 0.5, None), ("fixedB", 0.001, None, None),
                         ("B", 0.001, 0.7, None), ("T", 0.0025, 0.15, 0.50)]}
# environment BOARD_RULES=fixedA,T selects rules (default: all but T, the boards of 08/12 morning)
_sel = os.environ.get("BOARD_RULES", "fixedA,A,fixedB,B").split(",")
RULES = {fam: [r for r in rules if r[0] in _sel] for fam, rules in ALL_RULES.items()}
OUT = open(os.path.join(BOARD, "board.jsonl"), "w")
_override = []          # (cut_p, cut_n) returned by iso_values while drawing a rule


def _iso_at_share(absvals, weights, share):
    order = np.argsort(absvals)[::-1]
    c = np.cumsum(weights[order]) / weights.sum()
    return float(absvals[order][min(np.searchsorted(c, share), len(c) - 1)])


def _iso(original):
    def iso_values(data, IsoContourPercent=30):
        return _override[-1] if _override else original(data, IsoContourPercent=IsoContourPercent)
    return iso_values


def _wrap(module, fname, family_of):
    original = getattr(module, fname)
    signature = inspect.signature(original)
    is_list = fname in ("viz_MO", "viz_EDD", "viz_transition_density")

    def wrapper(*args, **kwargs):
        reduction = kwargs.pop("reduction", None)
        extra = {} if reduction is None else {"reduction": reduction}
        result = original(*args, **kwargs, **extra)
        bound = signature.bind_partial(*args, **kwargs)
        data = bound.arguments["data"]
        names = list(bound.arguments.get("file_names") or [bound.arguments.get("file_name")])
        series = list(data) if is_list else [data]
        for i, f in enumerate(series):
            if i >= len(names) or not names[i] or os.path.basename(names[i]) not in WANTED:
                continue
            name = os.path.basename(names[i])
            stem = name[:-4]
            family = family_of(name)
            fa = np.asarray(f, dtype=float).ravel()
            a = np.abs(fa)
            w = fa**2 if family == "orbital" else a
            shutil.copy(names[i], os.path.join(BOARD, f"{stem}__current.png"))
            # today's rule (per sign, share of the sum of the values: 20 % MO/NTO, 30 % others),
            # here on the data of the wrapper (full grid), the picture used the reduced grid
            cp, cn = today_iso(fa, IsoContourPercent=20 if fname == "viz_MO" else 30)
            inside = ((fa >= cp) if cp is not None else False) | ((fa <= cn) if cn is not None else False)
            OUT.write(json.dumps({"case": label, "picture": name, "family": family, "rule": "current",
                                  "iso": [cp, None if cn is None else -cn],
                                  "share": float(w[inside].sum() / w.sum()), "fallback": False}) + "\n")
            for rule, fixed, floor, ceiling in RULES[family]:
                c = fixed
                if ceiling is not None:
                    c = max(c, _iso_at_share(a, w, ceiling))
                if floor is not None:
                    c = min(c, _iso_at_share(a, w, floor))
                rec = {"case": label, "picture": name, "family": family, "rule": rule, "iso": c,
                       "share": float(w[a >= c].sum() / w.sum()),
                       "fallback": "floor" if c < fixed else "ceiling" if c > fixed else False}
                OUT.write(json.dumps(rec) + "\n")
                OUT.flush()
                _override.append((c if (fa >= c).any() else None, -c if (fa <= -c).any() else None))
                try:
                    args2 = dict(bound.arguments)
                    args2["data"] = [f] if is_list else f
                    target = os.path.join(BOARD, f"{stem}__{rule}.png")
                    if is_list:
                        args2["file_names"] = [target]
                    else:
                        args2["file_name"] = target
                    original(**args2, **extra)
                finally:
                    _override.pop()
        return result
    setattr(module, fname, wrapper)


for module in (wavefunction, excited_states, reactivity):
    module.iso_values = _iso(module.iso_values)
_wrap(wavefunction, "viz_MO", lambda n: "orbital")
_wrap(excited_states, "viz_EDD", lambda n: "density")
_wrap(excited_states, "viz_transition_density", lambda n: "density")
_wrap(reactivity, "viz_fukui_function", lambda n: "density")
_wrap(reactivity, "viz_dual_descriptor", lambda n: "density")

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
