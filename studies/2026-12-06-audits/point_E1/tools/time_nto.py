"""Time of the NTO grids, alone, in a real report (audit point E1, before commit 2: would computing
each NTO grid twice, once for its iso-value in data_enrichment and once to draw it, be cheap?).

usage: python time_nto.py CHECKOUT report.yaml
Runs the report as cli.py does, with orbitals_on_grid.nto_pair called twice per pair (the second call
is the recomputation; its result is checked identical to the first and the first is drawn) and the
drawing (wavefunction.viz_MO of the NTO) timed apart.
"""
import sys
import time

checkout, config_path = sys.argv[1:3]
sys.path.insert(0, checkout)
import numpy as np  # noqa: E402
import quchemreport.execution_engine.engine as engine  # noqa: E402
from quchemreport.config.yaml_loader import load_yaml_config  # noqa: E402
from quchemreport.data_enrichment import orbitals_on_grid  # noqa: E402
from quchemreport.visualization_engine import wavefunction  # noqa: E402

_nto_pair, _viz_MO = orbitals_on_grid.nto_pair, wavefunction.viz_MO
rows = []


def nto_pair(*args, **kwargs):
    t0 = time.perf_counter()
    first = _nto_pair(*args, **kwargs)
    t1 = time.perf_counter()
    second = _nto_pair(*args, **kwargs)
    t2 = time.perf_counter()
    same = all(np.array_equal(a, b) for a, b in zip(first, second))
    rows.append({"first": t1 - t0, "second": t2 - t1, "identical": same,
                 "points": int(np.asarray(first[1]).size), "MiB": sum(np.asarray(a).nbytes for a in first) / 2**20})
    return first


def viz_MO(*args, **kwargs):
    t0 = time.perf_counter()
    out = _viz_MO(*args, **kwargs)
    if kwargs.get("kind") == "NTO" and rows:
        rows[-1]["draw"] = time.perf_counter() - t0
    return out


orbitals_on_grid.nto_pair, wavefunction.viz_MO = nto_pair, viz_MO
start = time.perf_counter()
engine.run(load_yaml_config(config_path), yaml_path=config_path)
total = time.perf_counter() - start
print("\npair  first(s)  second(s)  draw(s)  identical  points  MiB(values+axes)")
for i, r in enumerate(rows, 1):
    print(f"{i:4d}  {r['first']:8.2f}  {r['second']:9.2f}  {r.get('draw', float('nan')):7.2f}  {r['identical']!s:9}  "
          f"{r['points']:7d}  {r['MiB']:6.1f}")
print(f"sum: first {sum(r['first'] for r in rows):.1f} s, second {sum(r['second'] for r in rows):.1f} s, "
      f"draw {sum(r.get('draw', 0) for r in rows):.1f} s; whole report {total:.0f} s")
