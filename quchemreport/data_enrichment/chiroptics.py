"""Transition dipoles and chiroptical quantities of the excited states.

Moved from data_enrichment.compute on 29/11/2026 (review step 4d): rotatory_strengths_velocity, dissymmetry_factor, dipole_angle, transition_dipole and their
thresholds. They were used by compute, by visualization_engine.generate_visualization and by
report_generator.generate_report, which imported them from compute (the biggest module of the
computation layer) for a few functions.
"""

import numpy as np

from quchemreport.data_enrichment import transition_densities
from quchemreport.utility_services.naming import spin_letter
from quchemreport.utility_services import messages
from quchemreport.utility_services.atom_order import best_match
from quchemreport.utility_services.parameters import (CHIRAL_MIRROR_RMSD, CHIRAL_ROTATORY_STRENGTH,
                                                       GAUGE_DISAGREEMENT_THRESHOLD)
from quchemreport.utility_services.units import (hartree_from_cm1_cclib, ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON,
                                                  DIPOLE_STRENGTH_PER_EBOHR2)


# Relative deviation |mu(grid) - mu(log)| / max(|mu(log)|, 0.1 au) beyond which the transition
# density drawn from the printed amplitudes is said to be approximate (20 degrees give 0.35).
# Measured 27/11/2026 (studies/2026-11-27-calibrations/transition_dipole): all the amplitudes X and Y
# (Gaussian IOp(9/40=4)) give 0.01-0.03; the default printing (X above 0.1) gives 1 to 7 on
# the bright states of acetone and HCFClBr, mostly by the missing Y amplitudes (TD-DFT).
TRANSITION_DIPOLE_TOLERANCE = 0.35
# Below this norm (e.bohr) the transition is taken as forbidden: no arrow
FORBIDDEN_DIPOLE = 1.0e-3


def mirror_distance(atoms_Z, coords):
    """RMSD (Angstrom) between a geometry and its mirror image once superimposed, the atoms
    renumbered among equivalent ones (atom_order.best_match); inf when no numbering keeps the bonds
    (chiral). Below parameters.CHIRAL_MIRROR_RMSD the geometry is achiral."""
    coords = np.asarray(coords, dtype=float).reshape(-1, 3)
    return best_match(list(atoms_Z), coords, list(atoms_Z), coords * [1.0, 1.0, -1.0], tol=CHIRAL_MIRROR_RMSD)[1]


def largest_rotatory_strength(rotatory_strengths):
    """max |R| of a log (10^-40 cgs), or None without rotatory strengths."""
    values = [abs(r) for r in (rotatory_strengths or []) if r is not None and np.isfinite(r)]
    return max(values) if values else None


def compute_chirality(computed_data):
    """Chirality of every log with rotatory strengths, from its own geometry.

    ``derived.excited_states.mirror_distance[i]`` (mirror_distance) and ``chiroptical[i]``: the
    geometry is chiral (above parameters.CHIRAL_MIRROR_RMSD) and one |R| is above
    parameters.CHIRAL_ROTATORY_STRENGTH. ``chiroptical`` decides the CD and CPL spectra and the
    magnetic transition dipoles and dissymmetry factors; the report says why a spectrum is missing
    (report_generator.excited_states.chiroptical_note).

    Why (06/12/2026, audit point A3, the maintainer's decisions): chirality is a property of the
    geometry. Deciding it from the rotatory strengths let numerical noise through: acetone with
    ORCA 6.1, achiral within 3e-4 A, has R up to 4.2 (known error 1.14); planar biphenyl, achiral
    within 8.4e-4 A, R up to 0.17 with Gaussian (tests/data gaussian/biphenyl). A chiral geometry
    whose every |R| is below the threshold gives a flat spectrum, which is not drawn either (the R
    are in the table). An achiral compound in a chiral conformation (twisted biphenyl) keeps its
    spectra: whether such conformations interconvert is for the chemist to judge.
    """
    excited = computed_data.derived.excited_states
    for i, rotatory_strengths in enumerate(computed_data.results.excited_states.et_rot):
        coords = computed_data.results.geometry.elements_3D_coords[i]
        atoms_Z = computed_data.molecule.atoms_Z[i]
        if rotatory_strengths is None or coords is None or atoms_Z is None:
            continue
        excited.mirror_distance[i] = mirror_distance(atoms_Z, coords)
        largest = largest_rotatory_strength(rotatory_strengths)
        excited.largest_rotatory_strength[i] = largest
        chiral = excited.mirror_distance[i] > CHIRAL_MIRROR_RMSD
        # the values of the decision in quchemreport.log (audit point E4, 07/12/2026)
        messages.debug(f"Chirality of {computed_data.metadata.log_files[i]}: RMSD to its mirror image "
                       f"{excited.mirror_distance[i]:.4f} A (chiral above {CHIRAL_MIRROR_RMSD} A), largest |R| "
                       + ("none" if largest is None else f"{largest:.3g}") + " (10^-40 cgs)")
        excited.chiroptical[i] = bool(chiral and largest is not None and largest > CHIRAL_ROTATORY_STRENGTH)
        if not chiral and largest is not None and largest > CHIRAL_ROTATORY_STRENGTH:
            messages.note(f"the rotatory strengths of {computed_data.metadata.log_files[i]} reach {largest:.2g} "
                          f"(10^-40 cgs) although its geometry is superimposable on its mirror image "
                          f"({excited.mirror_distance[i]:.1e} A): numerical noise of the program, no CD or CPL "
                          "spectrum.")




# Methods whose CD and CPL spectra are drawn from R(velocity): full linear response, where the two gauges converge
# to each other with the basis. Tamm-Dancoff methods (TDA, CIS) and every other or unknown method keep R(length)
# (spectrum_rotatory_strengths).
FULL_LINEAR_RESPONSE_METHODS = ("TD-DFT", "RPA")


def spectrum_rotatory_strengths(r_length, r_velocity, method):
    """Rotatory strengths (10^-40 cgs) of the CD and CPL spectra of a log, and their gauge: (R(velocity),
    "velocity") for full linear response (method TD-DFT or RPA, cclib metadata excited_states_method) when every
    state has one, else (R(length), "length"); (None, None) without rotatory strengths. One gauge for the whole
    log, never a mix.

    Why (audit finding F-SCI-3; rule approved by Thomas Cauchy on 15/12/2026; study
    studies/2026-12-06-audits/point_fsci3/FINDINGS.md):
    - Full linear response: in a finite basis R(length) depends on the origin chosen by the program and
      R(velocity) does not (Autschbach, Chirality 2009, 21, E116, doi:10.1002/chir.20789); the two converge to
      each other with the basis (Pescitelli and Bruhn, Chirality 2016, 28, 466, doi:10.1002/chir.22600):
      HCFClBr and camphor, ORCA 6.1 PBE0 tda false, within 3 % from def2-TZVP. R(velocity) is not closer to the
      converged value in a small basis (the basis error is 3 to 4 times the gap between the gauges): the reason
      is the independence of the origin.
    - Tamm-Dancoff (TDA, CIS): the gauges never converge, and R(length) is the closer to full TD-DFT: relative
      distance of the CD curves to full TD-DFT in the same basis, length 0.14-0.48, velocity 0.72-1.72
      (HCFClBr def2-SVP to def2-QZVPPD, camphor def2-SVP to def2-TZVPD); R(velocity) in TDA has the wrong sign
      of camphor S6 even at def2-TZVPD. Rejected: R(velocity) for every log (the plan of 14/12/2026), which
      degraded the TDA spectra, ORCA's default.
    - Other or unknown methods (EOM-CCSD, ADC(2), no method read): R(length), as before 15/12/2026, no study.
    Until 15/12/2026 every spectrum used R(length).
    """
    if (method in FULL_LINEAR_RESPONSE_METHODS and r_velocity is not None and len(r_velocity) > 0
            and all(v is not None and np.isfinite(v) for v in r_velocity)
            and (r_length is None or len(r_length) == len(r_velocity))):
        return list(r_velocity), "velocity"
    if r_length is not None:
        return list(r_length), "length"
    return None, None


def other_gauge_rotatory_strengths(r_length, r_velocity, gauge):
    """Rotatory strengths (10^-40 cgs) of the gauge the spectra do not use (gauge from spectrum_rotatory_strengths),
    for the dashed curve and the text files (audit finding F-SCI-3, commit 3); None when the log does not give
    them for every state."""
    other = r_length if gauge == "velocity" else r_velocity if gauge == "length" else None
    if other is None or len(other) == 0:
        return None
    if not all(v is not None and np.isfinite(float(v)) for v in other):
        return None
    return list(other)


def gauge_disagreement(main_curve, other_curve):
    """How much the CD (or CPL) curves of the two gauges contradict each other: the largest height, as a fraction
    of the largest |value| of its own curve, of a band of either curve where the other curve has the opposite
    sign, and the index of that band in the curves; (0.0, None) when no band is contradicted, (None, None)
    without the other curve. A band is a local maximum of |curve|.

    Why this measure (audit finding F-SCI-3, calibrated on 14/12/2026 with
    studies/2026-12-06-audits/point_fsci3/calibrate.py, which this reproduces): it is what a reader compares
    between two spectra, the sign of the bands, weighted by how visible the band is; a per-state comparison
    flagged states too weak to be seen. Its threshold is parameters.GAUGE_DISAGREEMENT_THRESHOLD. For the one
    band of a CPL spectrum it is 1 when the two R of the emitting state have opposite signs, else 0."""
    if main_curve is None or other_curve is None:
        return None, None
    main = np.asarray(main_curve, dtype=float).ravel()
    other = np.asarray(other_curve, dtype=float).ravel()
    if main.size != other.size or main.size < 3:
        return None, None
    worst, where = 0.0, None
    for a, b in ((main, other), (other, main)):
        peak = np.max(np.abs(a))
        if peak == 0:
            continue
        m = np.abs(a)
        bands = np.nonzero((m[1:-1] >= m[:-2]) & (m[1:-1] >= m[2:]) & (m[1:-1] > 0) & (a[1:-1] * b[1:-1] < 0))[0] + 1
        for i in bands:
            if m[i] / peak > worst:
                worst, where = float(m[i] / peak), int(i)
    return worst, where


def gauges_disagree(fraction):
    """Whether a CD or CPL spectrum is flagged: its gauge_disagreement reaches GAUGE_DISAGREEMENT_THRESHOLD
    (False without the other gauge). The one test of the flag, for the warning, the dashed curve, the caption
    and the JSON file."""
    return fraction is not None and fraction >= GAUGE_DISAGREEMENT_THRESHOLD


def rotatory_strengths_velocity(energies_cm, veldips, magdips):
    """Rotatory strengths in the velocity gauge (10^-40 cgs), R = ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON p.m / E
    (units.py), from the
    velocity transition dipoles p = <0|del|n> and the magnetic ones m (a.u., as cclib reads them,
    etveldips and etmagdips), and the energies E (cm-1, converted to hartree); None without them
    (from ORCA, cclib reads them only with our change not merged yet: README, cclib changes).

    Why (27/11/2026, Thomas Cauchy): reviewers ask for both gauges. R(length) depends on the
    origin of the program, R(velocity) does not; their agreement tells whether the sign of R is
    reliable. cclib reads R(length) only (etrotats), but the velocity and magnetic dipoles it
    reads give R(velocity): on HCFClBr (10 states, TD-PBE0/6-31G(d)) the values printed by Gaussian
    are found to 0.034 at most, the rounding of the printed vectors (4 decimals; S3 21.607 for
    21.641 printed, S10 34.983 for 34.982, S1 -0.548 for -0.565), with the same sign for every
    state. A new cclib attribute was not needed. ORCA prints the same vectors (magnetic ones in
    atomic units, e hbar / m_e = 2 Bohr magnetons): with the cclib branch orca-magnetic-dipoles,
    which stores them in Bohr magnetons, the R(velocity) printed by ORCA is found to 0.002 (HCFClBr,
    TDA, 10 states)."""
    if energies_cm is None or veldips is None or magdips is None:
        return None
    n = min(len(energies_cm), len(veldips), len(magdips))
    if n == 0 or n != len(energies_cm):
        return None
    values = []
    for e, p, m in zip(energies_cm[:n], veldips[:n], magdips[:n]):
        p, m = np.asarray(p, dtype=float), np.asarray(m, dtype=float)
        if e is None or e <= 0 or not (np.all(np.isfinite(p)) and np.all(np.isfinite(m))):
            values.append(None)
            continue
        values.append(float(ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON * (p @ m) / hartree_from_cm1_cclib(e)))
    return values


def dissymmetry_factor(rotatory_strength, dipole):
    """Dissymmetry (Kuhn) factor g = 4 R / D of a transition, from its rotatory strength
    (10^-40 cgs) and its electric transition dipole (e.bohr, D = |mu|^2); None when either is
    missing or the transition is forbidden."""
    if rotatory_strength is None or dipole is None:
        return None
    d = float(np.dot(dipole, dipole)) * DIPOLE_STRENGTH_PER_EBOHR2
    if d <= 0 or not np.isfinite(rotatory_strength):
        return None
    return 4.0 * rotatory_strength / d


def dissymmetry_factor_velocity(rotatory_strength_velocity, veldip, energy_cm):
    """Dissymmetry factor in the velocity gauge, g(velocity) = 4 R(velocity) / D(velocity), with the dipole
    strength D(velocity) = |p|^2 / dE^2 (atomic units: p = <0|del|n> in bohr^-1 as cclib reads it, etveldips;
    dE in hartree), converted like D(length) (DIPOLE_STRENGTH_PER_EBOHR2); None when a value is missing or
    the transition is forbidden.

    Why (audit finding F-SCI-3, Thomas Cauchy 14-15/12/2026, "afficher les deux g"): a TDIP picture in the
    velocity gauge has no density behind it (the velocity dipole is not the moment of a density), so the pictures
    stay in the length gauge and both g are given. D(velocity) is the dipole strength of the velocity
    oscillator strength f(velocity) = 2/3 |p|^2 / dE (atomic units), the one ORCA prints in "ABSORPTION SPECTRUM
    VIA TRANSITION VELOCITY DIPOLE MOMENTS": camphor ORCA 6.1 full TD-DFT S2, 2/3 x 0.00466 / 0.257480 = 0.01207
    for 0.012075615 printed (studies/2026-12-06-audits/point_fsci3/FINDINGS.md). In full TD-DFT with a
    converged basis D(velocity) = D(length); in TDA they differ, like the two R."""
    if rotatory_strength_velocity is None or veldip is None or energy_cm is None or energy_cm <= 0:
        return None
    p = np.asarray(veldip, dtype=float)
    if not np.all(np.isfinite(p)) or not np.isfinite(rotatory_strength_velocity):
        return None
    d = float(p @ p) / hartree_from_cm1_cclib(energy_cm) ** 2 * DIPOLE_STRENGTH_PER_EBOHR2
    if d <= 0:
        return None
    return 4.0 * rotatory_strength_velocity / d


def dipole_angle(dipole, magnetic):
    """Angle (degrees) between the electric transition dipole and the magnetic one as drawn
    (chiroptics.transition_dipole: acute for R > 0); None when either is missing or zero."""
    if dipole is None or magnetic is None:
        return None
    a, b = np.asarray(dipole, dtype=float), np.asarray(magnetic, dtype=float)
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na < 1e-12 or nb < 1e-12:
        return None
    return float(np.degrees(np.arccos(np.clip(a @ b / (na * nb), -1.0, 1.0))))


def transition_dipole(td_entry, log_dipole, symmetry, transitions, magnetic=None):
    """Transition density and dipole of one state, from an entry of
    data_enrichment.transition_densities.ES_densities (an ExcitedStateDensities).

    Turns the transition density of the entry, in place, into the charge transition density
    -rho_T (electrons of charge -1), with the phase that makes its dipole parallel to the
    dipole printed in the log: the arrow then goes from the negative to the positive regions
    of the picture. The sign of a transition density is arbitrary (phase of the state).

    Returns None for a spin-forbidden state of a restricted calculation (triplet: no charge
    transition density) or without signed amplitudes (ORCA without TDA prints only the
    weights), otherwise a dict: dipole (e.bohr, of the log when it prints one,
    else from the grid; None when forbidden), grid (dipole from the amplitudes), source
    ("log" or "grid"), deviation (see TRANSITION_DIPOLE_TOLERANCE, None without a log dipole),
    centre (bohr, mean position weighted by |rho_T|), magnetic (the magnetic transition dipole
    of the log, a.u., for a chiral molecule; else None).

    The magnetic dipole is given with the opposite sign of the one printed by Gaussian: the
    rotatory strength R(length) of Gaussian is -235.7 mu.m with the printed vectors (HCFClBr,
    10 states), so with -m an acute angle between the arrows means R > 0, as the "E-M Angle" of
    Gaussian. It is drawn when the phase of the state is that of the log (dipole of the log)."""
    rho_T = td_entry.transition_density
    if rho_T is None:       # no signed amplitudes (ORCA without TDA)
        return None
    mu_grid, centre = (np.asarray(v, dtype=float) for v in (td_entry.transition_dipole, td_entry.centre))
    if transition_densities.transition_density_factor(transitions) > 1.0 and spin_letter(symmetry) == "T":
        return None
    rho_T *= -1.0                       # charge density: its dipole is mu_grid
    exact = None if log_dipole is None else np.asarray(log_dipole, dtype=float)
    if exact is not None and np.linalg.norm(exact) > FORBIDDEN_DIPOLE and mu_grid @ exact < 0:
        rho_T *= -1.0
        mu_grid = -mu_grid
    deviation = None
    if exact is not None:
        deviation = float(np.linalg.norm(mu_grid - exact) / max(np.linalg.norm(exact), 0.1))
    dipole = exact if exact is not None else mu_grid
    m = None
    if magnetic is not None and exact is not None and np.all(np.isfinite(magnetic)):
        m = (-np.asarray(magnetic, dtype=float)).tolist()
    return {"dipole": None if np.linalg.norm(dipole) <= FORBIDDEN_DIPOLE else dipole.tolist(),
            "grid": mu_grid.tolist(), "source": "log" if exact is not None else "grid",
            "deviation": deviation, "centre": np.asarray(centre), "magnetic": m}
