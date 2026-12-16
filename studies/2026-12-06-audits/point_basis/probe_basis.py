"""F-SCI-1 probe (14/12/2026, approved by Thomas Cauchy: "go on, test point 3"), read only.

For every log of tests/data (each step), what the report has to compare the basis set: the name cclib gives
(metadata basis_set -> comp_details.general.basis_set_name), the number of basis functions (basis_set_size),
whether the basis set itself is printed (gbasis -> basis_set_md5), and the functional / method, the charge
and multiplicity, the formula (same molecule: same number of functions expected for one basis set).
Run from the repository root: python probe_basis.py > probe_basis.tsv
"""
import glob
import os
import sys
import warnings

sys.path.insert(0, os.getcwd())
warnings.filterwarnings("ignore")
from tests.helpers import read_steps  # noqa: E402

ROOT = "tests/data"
paths = sorted(p for p in glob.glob(f"{ROOT}/**/*", recursive=True)
               if os.path.isfile(p) and (p.endswith((".log", ".log.gz", ".out", ".out.gz"))))
print("\t".join(["log", "step", "program", "basis_set_name", "basis_set_size", "gbasis_printed", "md5",
                 "functional", "methods", "charge", "mult", "formula"]))
for p in paths:
    rel = os.path.relpath(p, ROOT)
    rel = rel[:-3] if rel.endswith(".gz") else rel   # tests.datafiles.log adds .gz
    solver = "gaussian" if rel.startswith("gaussian") else "orca"
    try:
        steps = read_steps(rel, solver)
    except Exception as exc:  # a probe: every log is listed, unreadable ones with the reason
        print(f"{rel}\t-\tERROR {type(exc).__name__}: {str(exc)[:120]}")
        continue
    for i, m in enumerate(steps):
        g = m.comp_details.general
        md5 = getattr(g, "basis_set_md5", None)
        print("\t".join(map(str, [rel, i + 1, g.package, g.basis_set_name, g.basis_set_size, md5 is not None,
                                  (md5 or "")[:8], g.functional, getattr(g, "last_theory", None),
                                  m.molecule.charge, m.molecule.multiplicity, m.molecule.formula])))
    sys.stdout.flush()
