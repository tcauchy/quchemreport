"""Calibration of the selection of the relevant excited states (roadmap point 1, 27/11/2026).

Rule studied: union of
- the lowest LOWEST singlets and LOWEST triplets;
- for each maximum of the broadened absorption curve, and of the positive and of the negative CD
  bands, at least SHARE of the largest maximum of that curve, the states that give together at
  least half of the curve at the maximum (largest contributions first); maxima closer than one
  FWHM to the last computed state are left out (the spectrum is cut there).
Usage: selection_study.py  -> prints, per molecule and share, the states kept and why."""
import contextlib, io, os, sys, tempfile
import numpy as np

sys.path.insert(0, "/home/mcadmin/quchemreport_qmckl_20261119")
sys.path.insert(0, "/applis/cclib/lib/python3.12/site-packages")
import cclib
from quchemreport.parser_engine.scanlog import split_logfile

FWHM = 3000.0
LOWEST = 3
HERE = os.path.dirname(os.path.abspath(__file__))
V = "/home/mcadmin/quchemreport_qmckl_20261119/validation"
CASES = {
    "[6]helicene (40 S, 20 T)": [f"{HERE}/helicene6.log"],
    "dye mol07 (30 S)": [f"{HERE}/dye07.log"],
    "acetone (10 S, 10 T)": [f"{V}/calculs_20261123/acetone/TD.log", f"{V}/calculs_20261123/acetone/TD_T.log"],
    "CHFClBr (10 S)": [f"{V}/calculs_20261127/tdip/hcfclbr_TDfull.log"],
}


def td_steps(path):
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        for step in split_logfile(path, "gaussian", tmp):
            d = cclib.io.ccread(step)
            if getattr(d, "etenergies", None) is not None and len(d.etenergies):
                yield d


def states_of(paths):
    """List of (label, energy cm-1, f, R) of all the states, singlets numbered S1..., triplets T1..."""
    states = []
    for p in paths:
        for d in td_steps(p):
            rot = getattr(d, "etrotats", None)
            for k, (e, f, sym) in enumerate(zip(d.etenergies, d.etoscs, d.etsyms)):
                spin = "T" if sym.lower().startswith("triplet") else "S"
                states.append([spin, float(e), float(f), float(rot[k]) if rot is not None and k < len(rot) else 0.0])
    for spin in "ST":
        same = sorted((s for s in states if s[0] == spin), key=lambda s: s[1])
        for n, s in enumerate(same, 1):
            s[0] = f"{spin}{n}"
    return states


def band_states(energies, heights, share, last):
    """States making the maxima of the curve sum_k h_k g(E - E_k) of at least share of the largest."""
    x = np.arange(min(energies) - 3 * FWHM, max(energies) + 3 * FWHM, 10.0)
    a = 4 * np.log(2) / FWHM ** 2
    contrib = heights[:, None] * np.exp(-a * (x[None] - energies[:, None]) ** 2)
    curve = contrib.sum(axis=0)
    kept = {}
    for sign in (1, -1):
        c = sign * curve
        if c.max() <= 0:
            continue
        peaks = [i for i in range(1, len(x) - 1) if c[i] >= c[i - 1] and c[i] >= c[i + 1] and c[i] > 0]
        top = max(c[i] for i in peaks)
        for i in peaks:
            if c[i] < share * top or x[i] > last - FWHM:
                continue
            part = sign * contrib[:, i]
            order = np.argsort(-part)
            total = 0.0
            for k in order:
                if part[k] <= 0 or total >= 0.5 * c[i]:
                    break
                total += part[k]
                kept.setdefault(int(k), f"band {1e7 / x[i]:.0f} nm" + ("" if sign > 0 else " (-)"))
    return kept


for name, paths in CASES.items():
    states = states_of(paths)
    singlets = [i for i, s in enumerate(states) if s[0][0] == "S"]
    triplets = [i for i, s in enumerate(states) if s[0][0] == "T"]
    print(f"\n{name}: {len(singlets)} singlets, {len(triplets)} triplets")
    for share in (0.05, 0.10, 0.20):
        why = {}
        for group in (singlets, triplets):
            for i in sorted(group, key=lambda i: states[i][1])[:LOWEST]:
                why.setdefault(i, []).append("lowest")
        if singlets:
            e = np.array([states[i][1] for i in singlets])
            last = e.max()
            for k, reason in band_states(e, np.array([states[i][2] for i in singlets]), share, last).items():
                why.setdefault(singlets[k], []).append("abs " + reason)
            rot = np.array([states[i][3] for i in singlets])
            if np.abs(rot).max() > 1e-3:
                for k, reason in band_states(e, rot, share, last).items():
                    why.setdefault(singlets[k], []).append("CD " + reason)
        kept = sorted(why, key=lambda i: states[i][1])
        print(f"  share {share:.0%}: {len(kept)} states: " +
              ", ".join(f"{states[i][0]}({'+'.join(sorted(set(r.split()[0] for r in why[i])))})" for i in kept))
