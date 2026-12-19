"""Conventions of the thermochemistry of each frequency calculation (audit finding F-SCI-5, 18/12/2026).

Why: the free energy and the entropy given by Gaussian and ORCA hold only with their conventions, which the
report did not state: the ideal gas at the temperature and pressure of the log (1 atm by default), the
rotational symmetry number of the point group the program found, the frequency scale factor, and the model of the
vibrational entropy, which is not the same in the two programs. Measured on the 26 frequency logs of
tests/data (studies, validation/fsci5_20261218/FINDINGS.md): ORCA 6.1 and 7.0 compute the vibrational
entropy with the quasi-RRHO of Grimme (Chem. Eur. J. 2012, 18, 9955; reference frequency 100 cm-1) by
default, Gaussian 09 with the harmonic oscillator. The same molecule thus gets another S and G from the two
programs when it has modes below about 100 cm-1 (acetone, methyl torsion at 24 cm-1).

The values of the log are not changed here: this module only describes them, and gives for a log in an
implicit solvent the change of standard state of G from the gas at the pressure of the log to a solution
at 1 mol/L, RT ln(c R T / P) (1.89 kcal/mol at 298.15 K and 1 atm), which neither program adds.
"""

import itertools
import math
from typing import Optional, Sequence

import numpy as np

from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.log_data import GAS_PHASE
from quchemreport.utility_services.parameters import LOW_FREQUENCY_THRESHOLD, SYMMETRY_TOLERANCE
from quchemreport.utility_services import messages
from quchemreport.utility_services.units import (AVOGADRO_PER_MOL, BOLTZMANN_HARTREE_PER_K, BOLTZMANN_J_PER_K,
                                                 HARTREE_J, KCAL_MOL_PER_HARTREE, KG_PER_U, M_PER_ANGSTROM,
                                                 MOL_M3_PER_MOL_L, PA_PER_ATM, PLANCK_J_S,
                                                 SPEED_OF_LIGHT_IN_CM_PER_S)


def vibrational_entropy_model(package: Optional[str], named_model: Optional[str]) -> Optional[str]:
    """Model of the vibrational entropy of one log.

    Parameters
    ----------
    package : str or None
        cclib package name ("Gaussian", "ORCA").
    named_model : str or None
        The model as the program names it (cclib metadata vibrational_entropy_model): "QRRHO" for ORCA 5
        and later.

    Returns
    -------
    str or None
        "QRRHO", "harmonic" for Gaussian, which does not name its model: its thermochemistry is the
        rigid rotor and harmonic oscillator of every mode (J. W. Ochterski, Thermochemistry in Gaussian,
        Gaussian, Inc., 2000); None for another program, or for ORCA without the model line (before
        ORCA 5, not tested).
    """
    if named_model:
        return named_model
    if (package or "").lower() == "gaussian":
        return "harmonic"
    return None


def solution_standard_state_correction(temperature: Optional[float], pressure: Optional[float]) -> Optional[float]:
    """Free energy change (hartree) from the ideal gas at the pressure of the log to 1 mol/L.

    G(1 mol/L) - G(gas, P) = k T ln(c R T / P), with c = 1 mol/L: the molar volume of the gas over that of
    the solution (the usual correction, e.g. 1.89 kcal/mol at 298.15 K and 1 atm). Gaussian and ORCA
    give G of the gas at P even in an implicit solvent: the solvation energy of the SCF is in the
    electronic energy, the translational entropy is that of the gas.

    Returns
    -------
    float or None
        None without temperature or pressure.
    """
    if not temperature or not pressure:
        return None
    gas_mol_per_m3 = pressure * PA_PER_ATM / (BOLTZMANN_J_PER_K * AVOGADRO_PER_MOL * temperature)
    return BOLTZMANN_HARTREE_PER_K * temperature * math.log(MOL_M3_PER_MOL_L / gas_mol_per_m3)


def _rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    """Matrix of the rotation by angle (radians) about axis (Rodrigues)."""
    a = axis / np.linalg.norm(axis)
    k = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
    return np.eye(3) + math.sin(angle) * k + (1.0 - math.cos(angle)) * k @ k


def _is_symmetry(rotation: np.ndarray, xyz: np.ndarray, atoms_z: np.ndarray, tolerance: float) -> bool:
    """Whether the rotation brings every atom within tolerance of an atom of the same element, and back."""
    moved = xyz @ rotation.T
    for z in np.unique(atoms_z):
        d = np.linalg.norm(xyz[atoms_z == z][:, None, :] - moved[atoms_z == z][None, :, :], axis=2)
        if d.min(axis=1).max() > tolerance or d.min(axis=0).max() > tolerance:
            return False
    return True


def geometry_symmetry_number(coordinates: Sequence[float], atoms_z: Sequence[int],
                             tolerance: float = SYMMETRY_TOLERANCE) -> int:
    """Rotational symmetry number of a geometry: the number of proper rotations (identity included) that leave it
    unchanged within tolerance (Angstrom).

    Why it is computed here: the program takes the symmetry number from the point group it finds with its own,
    tight, tolerance; a molecule optimized slightly off its symmetry then gets 1, and its rotational entropy is
    too large by R ln(sigma) (acetone, C2v: Gaussian 09 and ORCA 6.1 / 7.0 used 1; validation/fsci5_20261218).

    How: centre on the atomic numbers (any weight equal on equivalent atoms keeps the symmetry elements). For an
    asymmetric top every rotation axis is a principal axis of inertia and only C2 rotations are possible: test
    the three axes. Otherwise (symmetric and spherical tops) test C2 to C6 about the principal axes, the atoms and
    the midpoints of pairs of the same element at the same distance from the centre, then close the set of
    rotations under products. Linear molecules: 2 when a C2 perpendicular to the axis exists (D-inf-h), else 1.
    Rotations of order above 6 are not searched (no molecule of the tests needs them).
    """
    z = np.asarray(atoms_z)
    xyz = np.asarray(coordinates, dtype=float).reshape((-1, 3))
    if len(z) < 2:
        return 1
    xyz = xyz - (z[:, None] * xyz).sum(axis=0) / z.sum()
    r2 = (xyz ** 2).sum(axis=1)
    inertia = (z[:, None, None] * (r2[:, None, None] * np.eye(3) - np.einsum("ij,ik->ijk", xyz, xyz))).sum(axis=0)
    moments, axes = np.linalg.eigh(inertia)
    scale = max(moments[2], 1e-12)
    if moments[0] < 1e-3 * scale:
        return 2 if _is_symmetry(_rotation(axes[:, 1], math.pi), xyz, z, tolerance) else 1
    degenerate = (moments[1] - moments[0] < 1e-2 * scale) or (moments[2] - moments[1] < 1e-2 * scale)
    if not degenerate:
        return 1 + sum(_is_symmetry(_rotation(axes[:, k], math.pi), xyz, z, tolerance) for k in range(3))
    candidates = [axes[:, k] for k in range(3)] + [p for p in xyz if np.linalg.norm(p) > tolerance]
    for i, j in itertools.combinations(range(len(z)), 2):
        middle = (xyz[i] + xyz[j]) / 2
        if z[i] == z[j] and abs(math.sqrt(r2[i]) - math.sqrt(r2[j])) < tolerance and np.linalg.norm(middle) > tolerance:
            candidates.append(middle)
    rotations = [np.eye(3)]
    for axis in candidates:
        for order in range(2, 7):
            rotation = _rotation(axis, 2 * math.pi / order)
            if (_is_symmetry(rotation, xyz, z, tolerance)
                    and not any(np.allclose(rotation, known, atol=1e-2) for known in rotations)):
                rotations.append(rotation)
    grown = True
    while grown and len(rotations) <= 60:     # 60: the rotations of the icosahedral group
        grown = False
        for a, b in itertools.product(list(rotations), repeat=2):
            product = a @ b
            if not any(np.allclose(product, known, atol=5e-2) for known in rotations):
                rotations.append(product)
                grown = True
    return len(rotations)


def compute_thermochemistry_conventions(computed_data: ComputedData) -> None:
    """Fill ``derived.thermochemistry`` for every log with a temperature (a frequency calculation)."""
    freq = computed_data.comp_details.freq
    derived = computed_data.derived.thermochemistry
    package = computed_data.comp_details.general.package
    for i, temperature in enumerate(freq.temperature):
        if temperature is None:
            continue
        derived.vibrational_entropy_model[i] = vibrational_entropy_model(package, freq.vibrational_entropy_model[i])
        solvent = computed_data.comp_details.general.solvent[i]
        # implicit solvent read (not the gas phase, not a model asked in the input and not read)
        if solvent and solvent != GAS_PHASE and not solvent.startswith("unknown"):
            derived.solution_standard_state_correction[i] = solution_standard_state_correction(
                temperature, freq.pressure[i])
        # Symmetry number of the geometry against the one the program used
        coordinates = computed_data.results.geometry.elements_3D_coords[i]
        atoms_z = computed_data.molecule.atoms_Z[i]
        sigma_program = freq.rotational_symmetry_number[i]
        if coordinates is not None and atoms_z is not None:
            sigma = geometry_symmetry_number(coordinates, atoms_z)
            derived.geometry_symmetry_number[i] = sigma
            if sigma_program and sigma > sigma_program:
                derived.symmetry_free_energy_shift[i] = BOLTZMANN_HARTREE_PER_K * temperature * math.log(sigma / sigma_program)
                messages.warning(
                    f"{computed_data.metadata.log_files[i]}: the program used the rotational symmetry number "
                    f"{sigma_program}, the geometry has {sigma} (rotations within {SYMMETRY_TOLERANCE} A): its entropy "
                    f"is too large and its free energy too low by RT ln({sigma}/{sigma_program}) = "
                    f"{derived.symmetry_free_energy_shift[i] * KCAL_MOL_PER_HARTREE:.2f} kcal/mol. Optimize with the "
                    f"symmetry imposed, or more tightly, for the program to find it.")
        # Real frequencies below the reference of the quasi-RRHO
        frequencies = computed_data.results.freq.vibrational_freq[i]
        if frequencies is not None:
            derived.low_frequencies[i] = [float(f) for f in frequencies if 0 < f < LOW_FREQUENCY_THRESHOLD]


def _harmonic_modes(frequencies: Sequence[float], temperature: float):
    """Real frequencies (cm-1), and per mode: energy h c nu (J), x = h c nu / k T and harmonic entropy (hartree/K)."""
    nu = np.array([f for f in frequencies if f > 0], dtype=float)
    energy = PLANCK_J_S * SPEED_OF_LIGHT_IN_CM_PER_S * nu                    # J per mode
    x = energy / (BOLTZMANN_J_PER_K * temperature)
    entropy = BOLTZMANN_J_PER_K * (x / np.expm1(x) - np.log(-np.expm1(-x))) / HARTREE_J
    return nu, energy, x, entropy


def harmonic_vibrations(frequencies: Sequence[float], temperature: float):
    """Zero-point energy, thermal vibrational energy above it (hartree) and vibrational entropy (hartree/K) of
    harmonic oscillators (the formulas of J. W. Ochterski, Thermochemistry in Gaussian, 2000; those of Gaussian and of
    ORCA's energies). Only the real frequencies (cm-1) count, as in both programs.

    Checked on 18/12/2026 (validation/fsci5_20261218/scale/prototype.py) against the vibrational parts the
    programs print: Gaussian 09 acetone, biphenyl, camphor: zero-point energy within 4.4e-7 hartree, vibrational
    E (thermal) and S equal to the 0.001 kcal/mol and cal/(mol K) printed; ORCA 6.1 / 7.0: zero-point energy
    within 6e-8 and thermal vibrational energy within 4.5e-7 hartree (frequencies printed with 2 decimals).
    """
    _, energy, x, entropy = _harmonic_modes(frequencies, temperature)
    return 0.5 * energy.sum() / HARTREE_J, (energy / np.expm1(x)).sum() / HARTREE_J, entropy.sum()


# Exponent of the damping function of the quasi-RRHO entropy: Grimme, Chem. Eur. J. 2012, 18, 9955, eq. 8 (alpha = 4)
QRRHO_ALPHA = 4


def mean_moment_of_inertia(coordinates: Sequence[float], masses: Sequence[float]) -> float:
    """Mean of the three principal moments of inertia of the molecule (kg m2), from its coordinates (angstrom, flat x y z
    list) and the masses of the program (u)."""
    m = np.asarray(masses, dtype=float) * KG_PER_U
    xyz = np.asarray(coordinates, dtype=float).reshape(-1, 3) * M_PER_ANGSTROM
    xyz = xyz - (m[:, None] * xyz).sum(axis=0) / m.sum()
    inertia = (m[:, None, None] * ((xyz ** 2).sum(axis=1)[:, None, None] * np.eye(3)
                                   - np.einsum("ij,ik->ijk", xyz, xyz))).sum(axis=0)
    return float(np.linalg.eigvalsh(inertia).mean())


def quasi_rrho_entropy(frequencies: Sequence[float], temperature: float, reference: float, b_av: float) -> float:
    """Vibrational entropy (hartree/K) of the quasi-RRHO model of Grimme (Chem. Eur. J. 2012, 18, 9955, eqs. 4-8): each
    mode interpolates between the harmonic entropy and that of a free rotor of moment mu' = mu B_av / (mu + B_av), mu =
    h / (8 pi^2 nu), with the weight 1 / (1 + (reference / nu)^4).

    B_av, the moment that limits that of the slow modes, is fixed to 1e-44 kg m2 in the paper. ORCA's values are
    reproduced with B_av = the mean principal moment of inertia of the molecule, not with 1e-44 (measured on 18-19/12/2026,
    validation/fsci5_20261218/scale/compare_programs.py, ORCA 7.0: acetone, mode at 22.8 cm-1, T S within 2.5e-7 hartree
    against 4.3e-6 with 1e-44, at the factors 1 and 0.97; biphenyl, lowest mode 66 cm-1, does not tell the two apart, 4-5e-7).
    ORCA's documentation is not available here: this choice of ORCA is TO BE CONFIRMED. It matters little for the scaled
    values, which add to ORCA's value the change of this entropy only: with 1e-44 instead, they would be off by 1.5e-7
    hartree (0.1 cal/mol) on acetone at 0.97 (delta_robustness.py there).
    """
    nu, _, _, harmonic = _harmonic_modes(frequencies, temperature)
    mu = PLANCK_J_S / (8 * math.pi ** 2 * SPEED_OF_LIGHT_IN_CM_PER_S * nu)       # kg m2 (nu in cm-1, c in cm/s)
    mu_eff = mu * b_av / (mu + b_av)
    rotor = BOLTZMANN_J_PER_K * (0.5 + np.log(np.sqrt(8 * math.pi ** 3 * mu_eff * BOLTZMANN_J_PER_K * temperature
                                                     / PLANCK_J_S ** 2))) / HARTREE_J
    weight = 1 / (1 + (reference / nu) ** QRRHO_ALPHA)
    return float((weight * harmonic + (1 - weight) * rotor).sum())


def _program_scaled(factor: Optional[float], what: str) -> Optional[str]:
    """Why the factor of the user is not applied to a log, None when it is: only to frequencies the program did not scale
    (rule (i), approved by Thomas Cauchy on 19/12/2026: one factor per value, never a factor on top of another)."""
    if factor == 1.0:
        return None
    if factor is None:
        return f"the program does not print the scale factor of its {what}: the factor of the user is not applied"
    return f"the program already scaled its {what} by {factor:g}: the factor of the user is not applied"


def scaled_thermochemistry(computed_data: ComputedData, thermochemistry_factor: Optional[float],
                           ir_factor: Optional[float]) -> None:
    """Thermochemistry and IR wavenumbers with the frequencies scaled by the factors the user gave
    (output.include.frequencies.thermochemistry_scale_factor, IR_scale_factor; audit finding F-SCI-5, decided by
    Thomas Cauchy on 18/12/2026: two separate factors, shown as the user's since their source is not checked).

    The values of the program are kept, and only their vibrational part is replaced: value(scaled) = value(log) +
    vib(scaled frequencies) - vib(frequencies of the log). The translational, rotational and electronic parts, which the
    scaling does not touch, thus stay those of the program. Energies: harmonic (harmonic_vibrations), as in both
    programs; zero-point energy, thermal energy, enthalpy (= thermal energy + kT, same change). Entropy: the model of the
    program, harmonic (Gaussian) or quasi-RRHO (ORCA 5 and later, quasi_rrho_entropy; option 3 approved by Thomas Cauchy
    on 19/12/2026), and G = H - TS. Checked against the programs' own scaling at 0.97 (tests/data acetone FREQ_scaled097):
    Gaussian 09 to its printed digits, ORCA 7.0 within 1e-6 hartree.

    Not applied to a log whose frequencies the program scaled itself, or whose factor it does not print (_program_scaled).
    The entropy and G are not recomputed when the model of the program is not reproduced (quasi-RRHO without its printed
    reference frequency or without the masses and geometry of the log).
    """
    derived = computed_data.derived.thermochemistry
    derived.thermochemistry_scale_factor, derived.IR_scale_factor = thermochemistry_factor, ir_factor
    freq, results = computed_data.comp_details.freq, computed_data.results.freq
    for i, frequencies in enumerate(results.vibrational_freq):
        if frequencies is None:
            continue
        if ir_factor is not None:
            derived.IR_scale_factor_not_applied[i] = _program_scaled(freq.vibfreqs_scale_factor[i], "printed frequencies")
            if derived.IR_scale_factor_not_applied[i] is None:
                derived.scaled_frequencies[i] = [float(f) * ir_factor for f in frequencies]
            else:
                messages.warning(f"{computed_data.metadata.log_files[i]}: {derived.IR_scale_factor_not_applied[i]} "
                                 f"(IR_scale_factor).")
        temperature = freq.temperature[i]
        if thermochemistry_factor is None or temperature is None or results.zero_point_energy[i] is None:
            continue
        derived.scale_factor_not_applied[i] = _program_scaled(freq.thermochemistry_frequency_scale_factor[i],
                                                              "thermochemistry")
        if derived.scale_factor_not_applied[i] is not None:
            messages.warning(f"{computed_data.metadata.log_files[i]}: {derived.scale_factor_not_applied[i]} "
                             f"(thermochemistry_scale_factor).")
            continue
        scaled = [f * thermochemistry_factor for f in frequencies]
        zpe, thermal, entropy = harmonic_vibrations(frequencies, temperature)
        zpe_s, thermal_s, entropy_s = harmonic_vibrations(scaled, temperature)
        derived.scaled_zero_point_energy[i] = results.zero_point_energy[i] + zpe_s - zpe
        d_energy = zpe_s + thermal_s - zpe - thermal
        if results.electronic_thermal_energy[i] is not None:
            derived.scaled_electronic_thermal_energy[i] = results.electronic_thermal_energy[i] + d_energy
        if results.enthalpy[i] is not None:
            derived.scaled_enthalpy[i] = results.enthalpy[i] + d_energy
        model = derived.vibrational_entropy_model[i]
        d_entropy = None
        if model == "harmonic":
            d_entropy = entropy_s - entropy
        elif model == "QRRHO":
            reference = freq.vibrational_entropy_reference_frequency[i]
            coordinates = computed_data.results.geometry.elements_3D_coords[i]
            masses = computed_data.molecule.atoms_masses[i]
            if reference is None or coordinates is None or masses is None:
                derived.entropy_not_scaled[i] = ("the reference frequency of the quasi-RRHO entropy is not printed (ORCA 6 and "
                                                 "later print it)" if reference is None
                                                 else "the masses or the geometry of the log are not read")
            else:
                b_av = mean_moment_of_inertia(coordinates, masses)
                d_entropy = (quasi_rrho_entropy(scaled, temperature, reference, b_av)
                             - quasi_rrho_entropy(frequencies, temperature, reference, b_av))
        else:
            derived.entropy_not_scaled[i] = "the model of the vibrational entropy of the program is not known"
        if d_entropy is None:
            continue
        if results.entropy[i] is not None:
            derived.scaled_entropy[i] = results.entropy[i] + d_entropy
        if results.free_energy[i] is not None:
            derived.scaled_free_energy[i] = results.free_energy[i] + d_energy - temperature * d_entropy
