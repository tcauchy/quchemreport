"""Point 10.6 (05/12/2026): models of tests/data whose core_electrons_per_atoms is None (cclib gives
no 'core electrons'), restricted ones among them (qmckl_backend.occupations sums it), and whether
they have MO coefficients (grids possible). Code: the checkout on PYTHONPATH."""
import glob, os, sys, contextlib, io
sys.path.insert(0, ".")
from tests.helpers import read_steps
rows = []
n_logs = 0
from tests.datafiles import log
for gz in sorted(glob.glob("tests/data/**/*.log.gz", recursive=True) + glob.glob("tests/data/**/*.out.gz", recursive=True)):
    rel = os.path.relpath(gz, "tests/data")[:-3]
    path = log(rel)
    solver = "orca" if rel.startswith("orca") else "gaussian"
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            models = read_steps(os.path.abspath(path), solver)
    except Exception as e:
        print(f"{rel}: not read ({type(e).__name__})"); continue
    n_logs += 1
    for k, m in enumerate(models):
        core = m.comp_details.general.core_electrons_per_atoms
        restricted = m.results.wavefunction.MO_energies is not None and len(m.results.wavefunction.MO_energies) == 1
        has_mo = m.results.wavefunction.MO_coefs is not None
        if core is None:
            rows.append((rel, k, restricted, has_mo))
print(f"logs read: {n_logs}; models with core_electrons_per_atoms None: {len(rows)}")
for r in rows:
    print(f"  {r[0]} step {r[1]}: restricted {r[2]}, MO coefficients {r[3]}")
