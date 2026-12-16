"""F-SCI-2 sweep (14/12/2026): level_of_theory of every step of every log of tests/data with the code of the branch
fsci2-methods; lists the steps that would be left out of a report (None) and the distinct levels per folder.
Run from the repository root of that checkout."""
import collections, glob, os, sys, warnings
sys.path.insert(0, os.getcwd())
warnings.filterwarnings("ignore")
from tests.helpers import read_steps  # noqa: E402
from quchemreport.utility_services.log_data import level_of_theory  # noqa: E402

ROOT = "tests/data"
paths = sorted(p for p in glob.glob(f"{ROOT}/**/*", recursive=True)
               if os.path.isfile(p) and p.endswith((".log", ".log.gz", ".out", ".out.gz")))
levels = collections.defaultdict(set)
for p in paths:
    rel = os.path.relpath(p, ROOT)
    rel = rel[:-3] if rel.endswith(".gz") else rel
    try:
        steps = read_steps(rel, "gaussian" if rel.startswith("gaussian") else "orca")
    except Exception as exc:
        print(f"UNREADABLE {rel}: {type(exc).__name__}: {str(exc)[:100]}")
        continue
    for i, m in enumerate(steps):
        g = m.comp_details.general
        level = level_of_theory(g)
        levels[os.path.dirname(rel)].add(level)
        if m.results.wavefunction.total_molecular_energy is None:
            print(f"NO SCF ENERGY {rel} step {i + 1}")
        if level is None:
            print(f"LEFT OUT {rel} step {i + 1}: functional {g.functional!r}, last_theory {g.last_theory!r}")
    sys.stdout.flush()
for folder, ls in sorted(levels.items()):
    print(f"{folder}: {sorted(map(str, ls))}")
