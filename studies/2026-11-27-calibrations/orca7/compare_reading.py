"""Compare the reading of ORCA 6.1 and ORCA 7.0 outputs of the same inputs (12/12/2026).

Two levels, for every job present in both <molecule>/v61 and <molecule>/v70:
1. cclib alone (ccread): attributes present in one version only, shapes that differ, and the
   largest difference of the main numerical attributes;
2. QuChemReport's reading (split_logfile + logfile_to_obj -> LogData, the models the report is
   built from): fields filled in one version only (None / empty in the other), and the largest
   relative difference of the numbers of the fields filled in both.

Differences of the numbers are expected at the level of the convergence of the programs; a field
or attribute present in one version only is what to look at.

Usage: python -I compare_reading.py <molecule> [<job> ...]   (run from this folder's parent repo
       root, with the environment of QuChemReport).
"""
import contextlib
import io
import math
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, REPO)

MAIN = ["natom", "nbasis", "nmo", "scfenergies", "atomcoords", "moenergies", "mocoeffs",
        "vibfreqs", "vibirs", "etenergies", "etoscs", "etrotats", "etdips", "etveldips",
        "etmagdips", "etsyms", "moments", "atomcharges", "homos", "mult", "charge"]


def ccread(path):
    import cclib
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return cclib.io.ccread(path)


def leaves(obj, prefix=""):
    """Flatten a pydantic dump into {dotted key: value}."""
    out = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.update(leaves(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(obj, (list, tuple)) and obj and isinstance(obj[0], (dict, list, tuple)):
        for i, v in enumerate(obj):
            out.update(leaves(v, f"{prefix}[{i}]"))
    else:
        out[prefix] = obj
    return out


def empty(v):
    return v is None or (isinstance(v, (list, tuple, dict, str)) and len(v) == 0)


def numbers(v):
    try:
        a = np.asarray(v, dtype=float)
    except (TypeError, ValueError):
        return None
    return a if a.size else None


def reldiff(a, b):
    if a.shape != b.shape:
        return None
    scale = max(np.max(np.abs(a)), np.max(np.abs(b)), 1e-300)
    return float(np.max(np.abs(a - b)) / scale)


def compare_cclib(p61, p70):
    d61, d70 = ccread(p61), ccread(p70)
    a61 = {k for k in vars(d61) if not k.startswith("_")}
    a70 = {k for k in vars(d70) if not k.startswith("_")}
    print(f"  cclib: only 6.1: {sorted(a61 - a70) or '-'}; only 7.0: {sorted(a70 - a61) or '-'}")
    for k in MAIN:
        if k in a61 and k in a70:
            x, y = getattr(d61, k), getattr(d70, k)
            try:
                xa, ya = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
            except (TypeError, ValueError):
                same = list(x) == list(y)
                print(f"    {k}: {'same' if same else 'DIFFERENT'} (non numeric)")
                continue
            if xa.shape != ya.shape:
                print(f"    {k}: SHAPE {xa.shape} vs {ya.shape}")
            else:
                r = reldiff(xa, ya)
                print(f"    {k}: shape {xa.shape}, max rel. diff {r:.1e}")


def compare_logdata(p61, p70, program="orca"):
    from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
    models = []
    for p in (p61, p70):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            steps = split_logfile(p, program, tmp)
            models.append([logfile_to_obj(s) for s in steps])
    m61, m70 = models
    print(f"  QuChemReport: steps {len(m61)} (6.1) / {len(m70)} (7.0)")
    for i, (s61, s70) in enumerate(zip(m61, m70)):
        l61, l70 = leaves(s61.model_dump()), leaves(s70.model_dump())
        only61 = sorted(k for k in l61 if not empty(l61[k]) and empty(l70.get(k)))
        only70 = sorted(k for k in l70 if not empty(l70[k]) and empty(l61.get(k)))
        print(f"    step {i + 1}: filled in 6.1 only: {only61 or '-'}")
        print(f"    step {i + 1}: filled in 7.0 only: {only70 or '-'}")
        worst = []
        for k in sorted(set(l61) & set(l70)):
            a, b = l61[k], l70[k]
            if empty(a) or empty(b):
                continue
            na, nb = numbers(a), numbers(b)
            if na is None or nb is None:
                if a != b and not isinstance(a, (bool, int, float)):
                    worst.append((math.inf, k, f"{str(a)[:60]!r} vs {str(b)[:60]!r}"))
                continue
            r = reldiff(na, nb)
            if r is None:
                worst.append((math.inf, k, f"shape {na.shape} vs {nb.shape}"))
            elif r > 1e-6:
                worst.append((r, k, ""))
        worst.sort(key=lambda t: -t[0])
        for r, k, note in worst[:12]:
            print(f"      {k}: {'differs' if r == math.inf else f'{r:.1e}'} {note}")
        if not worst:
            print("      all common numbers within 1e-6 (relative)")


def main():
    mol = sys.argv[1]
    jobs = sys.argv[2:] or sorted(f[:-4] for f in os.listdir(os.path.join(HERE, mol, "v70"))
                                  if f.endswith(".out"))
    for job in jobs:
        p61 = os.path.join(HERE, mol, "v61", job + ".out")
        p70 = os.path.join(HERE, mol, "v70", job + ".out")
        if not (os.path.exists(p61) and os.path.exists(p70)):
            continue
        print(f"== {mol} {job}")
        for f in (compare_cclib, compare_logdata):
            try:
                f(p61, p70)
            except Exception as e:  # report and go on: a reading failure is a finding
                print(f"  {f.__name__} FAILED: {type(e).__name__}: {e}")


if __name__ == "__main__":
    main()
