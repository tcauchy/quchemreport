"""E4 units (07/12/2026): sample values of every numeric LogData field, Gaussian and ORCA, beside the
line of the log that gives the same quantity, to tell the unit. usage (repository root, under xvfb):
python validation/audits_20261206/point_E4/units/measure.py"""
import gzip, re, numpy as np
from tests.helpers import read_steps, log

def first(path, pattern, n=1):
    p = log(path)
    with (gzip.open(p, "rt", errors="replace") if p.endswith(".gz") else open(p, errors="replace")) as f:
        hits = [l.rstrip() for l in f if re.search(pattern, l)]
    return hits[:n] if n > 0 else hits[n:]

def show(label, value, path=None, pattern=None, n=1):
    v = value
    if isinstance(v, list) and len(v) > 4: v = v[:4] + ["..."]
    print(f"  {label:42s} {v}")
    if pattern:
        for l in first(path, pattern, n): print(f"  {'':42s} log: {l.strip()[:120]}")

for prog, d, opt, freq, td, tdfull in (("gaussian", "gaussian/h2co", "OPT.log", "FREQ.log", "TD.log", "TD_full.log"),
                                       ("orca", "orca6/h2co", "OPT_FREQ.out", "OPT_FREQ.out", "TD.out", "TD_noTDA.out")):
    print(f"===== {prog}")
    o = read_steps(f"{d}/{opt}", prog)[-1 if prog == "gaussian" else 0]
    w, g, m, c = o.results.wavefunction, o.results.geometry, o.molecule, o.comp_details
    h = w.homo_indexes[0]
    show("MO_energies HOMO", w.MO_energies[0][h], f"{d}/{opt}", r"Alpha  occ. eigenvalues|^\s+%d\s+2\.0000\s" % h, -1)
    show("total_molecular_energy", w.total_molecular_energy, f"{d}/{opt}", r"SCF Done|FINAL SINGLE POINT ENERGY", -1)
    show("starting_energy", m.starting_energy)
    show("starting_nuclear_repulsion", m.starting_nuclear_repulsion, f"{d}/{opt}", r"nuclear repulsion energy|Nuclear Repulsion\s+:", 1)
    show("nuclear_repulsion_energy_from_xyz", g.nuclear_repulsion_energy_from_xyz, f"{d}/{opt}", r"nuclear repulsion energy|Nuclear Repulsion\s+:", -1)
    show("starting_geometry[0]", m.starting_geometry[0] if m.starting_geometry else None)
    show("elements_3D_coords", g.elements_3D_coords[:6])
    show("geometric_values[-1]", g.geometric_values[-1] if g.geometric_values else None, f"{d}/{opt}", r"Maximum Force|RMS gradient|MAX gradient|RMS step|MAX step|Energy change", -5 if prog == "orca" else -4)
    show("geometric_targets", c.geometry.geometric_targets)
    show("scf_targets[-1]", c.general.scf_targets[-1] if c.general.scf_targets else None)
    show("SCF_values", w.SCF_values)
    show("virial_ratio", w.virial_ratio, f"{d}/{opt}", r"Virial ratio|virial", -1)
    show("Mulliken_partial_charges", w.Mulliken_partial_charges)
    show("moments[1] (dipole)", w.moments[1] if w.moments and len(w.moments) > 1 else None, f"{d}/{opt}", r"Dipole moment \(field-independent|Magnitude \(Debye\)|Total Dipole Moment", -1)
    show("moments[2] (quadrupole)", w.moments[2] if w.moments and len(w.moments) > 2 else None, f"{d}/{opt}", r"Quadrupole moment \(field-independent", -1)
    show("moments[0] (origin)", w.moments[0] if w.moments else None)
    f = read_steps(f"{d}/{freq}", prog)[-1]
    fr, fc = f.results.freq, f.comp_details.freq
    show("temperature", fc.temperature, f"{d}/{freq}", r"Temperature\s+[0-9.]+ Kelvin|Temperature\s+\.\.\.", 1)
    show("vibrational_freq", fr.vibrational_freq, f"{d}/{freq}", r"Frequencies --|^\s+6:\s+[0-9.]+ cm", 1)
    show("vibrational_int", fr.vibrational_int, f"{d}/{freq}", r"IR Inten|^\s+6:\s+[0-9.]+\s+[0-9.]+", 1)
    show("entropy", fr.entropy, f"{d}/{freq}", r"^\s*Total\s+[0-9.]+\s+[0-9.]+\s+[0-9.]+$|Final entropy term", 1)
    show("enthalpy", fr.enthalpy, f"{d}/{freq}", r"Sum of electronic and thermal Enthalpies|Total Enthalpy", -1)
    show("free_energy", fr.free_energy, f"{d}/{freq}", r"Sum of electronic and thermal Free Energies|Final Gibbs free energy", -1)
    show("zero_point_energy", fr.zero_point_energy, f"{d}/{freq}", r"Zero-point correction|Zero point energy", -1)
    show("electronic_thermal_energy", fr.electronic_thermal_energy, f"{d}/{freq}", r"Sum of electronic and thermal Energies|Total thermal energy", -1)
    show("vibration_disp[0][0]", fr.vibration_disp[0][0] if fr.vibration_disp else None)
    show("polarizabilities", fr.polarizabilities)
    for name in (td, tdfull):
        t = read_steps(f"{d}/{name}", prog)[-1 if prog == "orca" else 0]
        e = t.results.excited_states
        print(f"  --- {name}")
        show("et_energies", e.et_energies, f"{d}/{name}", r"Excited State\s+1:|^STATE\s+1:", 1)
        show("et_oscs", e.et_oscs)
        show("et_rot", e.et_rot, f"{d}/{name}", r"R\(length\)|R\(velocity\)|ROTATORY STRENGTH|CD SPECTRUM", 2)
        show("et_eldips[0:2]", e.et_eldips[:2] if e.et_eldips else None, f"{d}/{name}", r"Ground to excited state transition electric dipole|ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE", 1)
        show("et_veldips[0:2]", e.et_veldips[:2] if e.et_veldips else None, f"{d}/{name}", r"transition velocity dipole|VELOCITY DIPOLE MOMENTS", 1)
        show("et_magdips[0:2]", e.et_magdips[:2] if e.et_magdips else None, f"{d}/{name}", r"transition magnetic dipole|MAGNETIC DIPOLE", 1)
        show("et_transitions[0][:2]", e.et_transitions[0][:2] if e.et_transitions else None)
        show("nb_et_states", t.comp_details.excited_states.nb_et_states)
