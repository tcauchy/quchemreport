"""A3: geometric chirality of real geometries. For each geometry: the smallest RMSD between its mirror image
and itself after superposition, over the atom numberings that keep the bond graph (RDKit automorphisms:
equivalent atoms may exchange in the reflection). Small = achiral (superimposable on its mirror image).
Also max |R| of the TD logs (rotatory strengths, 1e-40 cgs) and the time. Read-only.
usage (repository root): python measure_chirality.py"""
import glob, gzip, io, logging, os, time
import numpy as np
import cclib
from rdkit import Chem
from quchemreport.utility_services import molecule_graph
from quchemreport.utility_services.geometry import superposition_rmsd

ROOT = os.getcwd()
def read(path):
    text = gzip.open(path, "rt").read() if path.endswith(".gz") else open(path, errors="replace").read()
    return cclib.io.ccread(io.StringIO(text), loglevel=logging.ERROR)

def chirality_rmsd(z, x, max_matches=100000):
    mol = molecule_graph.connectivity_molecule(z, x)
    perms = mol.GetSubstructMatches(mol, uniquify=False, useChirality=False, maxMatches=max_matches)
    m = x * [1, 1, -1]
    best = min(superposition_rmsd(m[list(p)], x) for p in perms)
    return best, len(perms)

cases = []
for p in ["tests/data/gaussian/h2co/OPT.log.gz", "tests/data/gaussian/o2/OPT.log.gz", "tests/data/gaussian/hcn_ts/OPT_FREQ.log.gz",
          "tests/data/gaussian/hcfclbr/OPT.log.gz", "tests/data/gaussian/hcfclbr/TD.log.gz", "tests/data/gaussian/ch3i/OPT.log.gz",
          "tests/data/orca6/h2co/OPT_FREQ.out.gz", "tests/data/orca6/h2co/OPT_ES1.out.gz", "tests/data/orca6/hcfclbr/OPT_FREQ.out.gz",
          "tests/data/orca6/hcfclbr/TD.out.gz", "tests/data/orca6/acetone_soc/OPT_ES1.out.gz", "tests/data/orca6/acetone_soc/OPT_ET1_SOC.out.gz",
          "validation/calculs_20261123/acetone_orca/OPT_FREQ.out", "validation/calculs_20261123/acetone_orca/OPT_ES1.out",
          "validation/calculs_20261123/acetone_orca/OPT_ET1.out", "validation/calculs_20261123/acetone_orca/TD.out",
          "validation/calculs_20261123/acetone_orca/TD_SOC.out",
          "validation/calculs_20261127/acetone_solv_g09/OPT.log", "validation/calculs_20261127/acetone_solv_orca/OPT.out",
          "validation/calculs_20261127/tdip/acetone_TDfull.log", "validation/calculs_20261127/tdip/hcfclbr_TDfull.log",
          "validation/calculs_20261127/selection/helicene6.log", "validation/calculs_20261127/selection/dye07.log",
          "validation/revue_corrections/phenantren_OPT_FREQ_2etapes.log"]:
    try:
        d = read(p)
    except Exception as exc:  # probe only
        print(f"{p}: ERROR {type(exc).__name__}"); continue
    r = getattr(d, "etrotats", None)
    cases.append((p, d.atomnos, d.atomcoords[-1], None if r is None else float(np.max(np.abs(r)))))
for f in sorted(glob.glob("tests/data/geometries/*.xyz")):
    lines = open(f).read().split("\n"); n = int(lines[0]); rows = [l.split() for l in lines[2:2 + n]]
    pt = Chem.GetPeriodicTable()
    cases.append((f, [pt.GetAtomicNumber(r[0]) for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows]), None))
print(f"{'geometry':70s} {'atoms':>5s} {'automorph':>9s} {'chirality RMSD (A)':>18s} {'max|R|':>8s} {'time (s)':>8s}")
for p, z, x, r in cases:
    t = time.time()
    try:
        c, k = chirality_rmsd(list(z), np.asarray(x, float))
        print(f"{p:70s} {len(z):5d} {k:9d} {c:18.2e} {'' if r is None else f'{r:8.3f}':>8s} {time.time() - t:8.2f}", flush=True)
    except Exception as exc:  # probe only
        print(f"{p:70s} {len(z):5d} ERROR {type(exc).__name__}: {exc}", flush=True)
