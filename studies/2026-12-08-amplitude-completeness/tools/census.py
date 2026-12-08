"""Point 2b, part 1: census of the sum of the printed squared amplitudes (sum X^2) per excited state.

Read only. Every TD log of tests/data, of validation/calculs_* and of the isovalue study is read with
the parser of the report (scanlog.logfile_to_obj, so split_deexcitations included: X only, as
excited_states.incomplete_amplitudes_warning sums them). One JSON line per state in census.jsonl:
file, program, TDA or full, multiplicity of the ground state, state, sum X^2, number of amplitudes,
smallest printed |c|, and sum Y^2 when the log prints de-excitations.

Run: PYTHONPATH=<repo> python census.py <list of logs> > census.jsonl
"""
import gzip
import json
import os
import re
import shutil
import sys
import tempfile

import numpy as np

from quchemreport.parser_engine import scanlog


def mode(path, text):
    """'TDA' or 'full' from the input echo of the log."""
    if "O   R   C   A" in text[:5000] or "* O   R   C   A *" in text:
        block = re.search(r"%tddft(.*?)\bend\b", text, re.IGNORECASE | re.DOTALL)
        if block and re.search(r"\btda\s+(false|0)\b", block.group(1), re.IGNORECASE):
            return "full"
        return "TDA"
    route = " ".join(re.findall(r"^ #.*$", text, re.MULTILINE)).lower()
    if re.search(r"\btda\b", route) or re.search(r"\bcis\b", route):
        return "TDA"
    return "full"


def main(paths):
    tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR"))
    for path in paths:
        local = path
        if path.endswith(".gz"):
            local = os.path.join(tmp, os.path.basename(path)[:-3])
            with gzip.open(path, "rb") as src, open(local, "wb") as dst:
                shutil.copyfileobj(src, dst)
        with open(local, errors="replace") as handle:
            text = handle.read()
        program = "orca" if "O   R   C   A" in text else "gaussian"
        try:
            model = scanlog.logfile_to_obj(local)
        except Exception as exc:  # census: record and go on
            print(json.dumps({"file": path, "error": repr(exc)[:300]}), flush=True)
            continue
        es = model.results.excited_states
        transitions = es.et_transitions or []
        deexc = getattr(es, "et_deexcitations", None) or []
        sym = es.et_sym or []
        for k, state in enumerate(transitions):
            if not state:
                continue
            c = np.array([a for _, _, a in state if np.isfinite(a)], dtype=float)
            y = np.array([a for _, _, a in deexc[k]], dtype=float) if k < len(deexc) and deexc[k] else None
            print(json.dumps({
                "file": path, "program": program, "mode": mode(path, text),
                "multiplicity": model.molecule.multiplicity, "state": k + 1,
                "sym": sym[k] if k < len(sym) else None,
                "x2": float(np.sum(c * c)), "n": int(c.size),
                "min_abs_c": float(np.min(np.abs(c))) if c.size else None,
                "n_non_finite": len(state) - int(c.size),
                "y2": float(np.sum(y * y)) if y is not None else None,
                "unrestricted": any(s[1] == 1 for s, _, _ in state),
            }), flush=True)
        if local != path:
            os.remove(local)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main(sys.argv[1:])
