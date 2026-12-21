"""|dE| of the last SCF (total_molecular_energy) between the models that conformity.select_reference_data could pair
before the SCF energy was required: same atoms, charge, multiplicity, medium, level of theory (log_data.level_of_theory),
basis set name and Cartesian geometry (geometry.same_geometry), over every step of every log of tests/data/*/*.

Run from the root of a checkout, in the environment of the tests (tests/run_tests.sh):
    PYTHONPATH=/applis/cclib/lib/python3.12/site-packages /applis/conda_envs/quchemreport/bin/python \
        studies/2026-12-21-same-state-scf/pairs.py > pairs.txt 2> pairs.err
Output: one line per pair, sorted by |dE| (hartree): |dE|, the two steps (path#step), their two energies.
"""
import glob
import itertools
import os
import sys

sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps  # noqa: E402
from quchemreport.utility_services.geometry import same_geometry  # noqa: E402
from quchemreport.utility_services.log_data import level_of_theory  # noqa: E402

rows = []
for folder in sorted(glob.glob("tests/data/*/*/")):
    solver = "orca" if "/orca" in folder else "gaussian"
    models = []
    for path in sorted(glob.glob(folder + "*.log.gz") + glob.glob(folder + "*.out.gz")):
        rel = os.path.relpath(path, "tests/data")[:-3]
        try:
            steps = read_steps(rel, solver)
        except Exception as e:  # a log that cannot be read has no pair
            print("SKIP", rel, type(e).__name__, file=sys.stderr)
            continue
        models += [(f"{rel}#{k + 1}", m) for k, m in enumerate(steps)]
    for (na, a), (nb, b) in itertools.combinations(models, 2):
        ga, gb = a.comp_details.general, b.comp_details.general
        if (a.molecule.charge, a.molecule.multiplicity) != (b.molecule.charge, b.molecule.multiplicity):
            continue
        if ga.solvent != gb.solvent or level_of_theory(ga) != level_of_theory(gb) or ga.basis_set_name != gb.basis_set_name:
            continue
        if not same_geometry(a, b):
            continue
        ea, eb = a.results.wavefunction.total_molecular_energy, b.results.wavefunction.total_molecular_energy
        if ea is not None and eb is not None:
            rows.append((abs(ea - eb), na, nb, ea, eb))
for d, na, nb, ea, eb in sorted(rows):
    print(f"{d:.3e}  {na}  {nb}  {ea:.9f} {eb:.9f}")
