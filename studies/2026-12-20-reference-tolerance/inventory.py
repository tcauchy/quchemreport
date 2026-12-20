"""D3 study (reference roles, 20/12/2026): how far apart are two ground-state calculations that the checks
consider the same point (same charge, multiplicity, medium, functional + dispersion, basis size, and nuclear
repulsion energy within the conformer tolerance of conformity, 5e-6 relative)?

Every log of tests/data/{gaussian,orca6,orca7}/<molecule>/ is parsed by quchemreport (each step); the pairs of
steps of one folder at the same point are listed with the difference of their SCF total energies and of their
zero-point energies. Run from the root of the repository:
  PYTHONPATH=/applis/cclib/lib/python3.12/site-packages:. python -B studies/2026-12-20-reference-tolerance/inventory.py OUT.tsv
"""
import glob
import itertools
import os
import sys

from tests.datafiles import DATA
from tests.helpers import read_steps

NRE_RELATIVE = 5e-6       # conformity.same_nre (tolerance of the conformer check)
HARTREE_EV = 27.211386245988

rows = []
for top, solver in (("gaussian", "gaussian"), ("orca6", "orca"), ("orca7", "orca")):
    for folder in sorted(glob.glob(os.path.join(DATA, top, "*"))):
        steps = []
        for path in sorted(glob.glob(os.path.join(folder, "*.log.gz")) + glob.glob(os.path.join(folder, "*.out.gz"))):
            rel = os.path.relpath(path, DATA)[:-3]
            try:
                models = read_steps(rel, solver)
            except Exception as error:               # a deliberately broken log: say it, go on
                print(f"skip {rel}: {type(error).__name__}: {error}", file=sys.stderr)
                continue
            for k, m in enumerate(models):
                g, w = m.comp_details.general, m.results.wavefunction
                energy = w.total_molecular_energy if w.total_energy_method == "SCF" else None
                freqs = m.results.freq.vibrational_freq
                steps.append(dict(log=f"{os.path.basename(rel)}#{k}", charge=m.molecule.charge,
                                  mult=m.molecule.multiplicity, medium=str(g.solvent),
                                  level=(str(g.functional), str(g.dispersion), g.basis_set_size),
                                  nre=m.results.geometry.nuclear_repulsion_energy_from_xyz, energy=energy,
                                  zpe=m.results.freq.zero_point_energy,
                                  imaginary=bool(freqs) and min(freqs) < 0,
                                  opt_done=m.results.geometry.OPT_DONE, version=g.package_version))
        for a, b in itertools.combinations(steps, 2):
            if (a["charge"], a["mult"], a["medium"], a["level"]) != (b["charge"], b["mult"], b["medium"], b["level"]):
                continue
            if a["nre"] is None or b["nre"] is None or abs(a["nre"] - b["nre"]) > NRE_RELATIVE * max(a["nre"], b["nre"]):
                continue
            d_e = abs(a["energy"] - b["energy"]) if a["energy"] is not None and b["energy"] is not None else None
            d_z = abs(a["zpe"] - b["zpe"]) if a["zpe"] is not None and b["zpe"] is not None else None
            rows.append((os.path.relpath(folder, DATA), a["log"], b["log"], a["charge"], a["mult"], a["medium"],
                         abs(a["nre"] - b["nre"]), d_e, d_z, a["imaginary"] or b["imaginary"]))

with open(sys.argv[1], "w") as out:
    out.write("folder\tlog_a\tlog_b\tcharge\tmult\tmedium\tdNRE_Eh\tdE_SCF_Eh\tdE_SCF_meV\tdZPE_Eh\timaginary\n")
    for f, a, b, c, mu, med, dn, de, dz, im in rows:
        out.write(f"{f}\t{a}\t{b}\t{c}\t{mu}\t{med}\t{dn:.2e}\t"
                  + (f"{de:.3e}\t{de * HARTREE_EV * 1000:.4f}" if de is not None else "\t")
                  + (f"\t{dz:.3e}" if dz is not None else "\t") + f"\t{im}\n")
print(f"{len(rows)} pairs")
