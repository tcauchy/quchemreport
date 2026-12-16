"""F4 design: orbitals needed for Lambda over all printed pairs, keeping the largest k^2 until a share
1 - DROP of sum k^2 (the dropped pairs change Lambda by at most DROP, since 0 <= O_ia <= 1)."""
import os, sys
import numpy as np
sys.path.insert(0, os.getcwd())
sys.path.insert(0, "validation/revue_complete_20261128/point_2b")
sys.path.insert(0, "validation/revue_complete_20261128/point_formulas")
from compare import load
from lambda_nto import kappa_pairs
for line in open("validation/revue_complete_20261128/point_formulas/cases.txt"):
    case, program, path = line.split()
    m = load(path, program)
    es = m.results.excited_states
    Y = es.et_deexcitations or [[] for _ in es.et_transitions]
    out = []
    for drop in (1e-3, 1e-4, 1e-5):
        mos, npairs = set(), 0
        for X_, Y_ in zip(es.et_transitions, Y):
            k = kappa_pairs(X_, Y_)
            w = sorted(((v * v, p) for p, v in k.items()), reverse=True)
            tot, acc = sum(a for a, _ in w), 0.0
            for a, p in w:
                if acc >= (1 - drop) * tot:
                    break
                acc += a; npairs += 1
                mos |= {(p[0][1], p[0][0]), (p[1][1], p[1][0])}
        out.append(f"drop {drop:g}: {npairs:5d} pairs, {len(mos):4d} orbitals")
    print(f"{case:13}", " | ".join(out), flush=True)
