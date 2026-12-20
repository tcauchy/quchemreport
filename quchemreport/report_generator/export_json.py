"""Every number of the report in a JSON file beside the PDF (audit point B2, the maintainer's decisions of
08/12/2026: units in the names of the keys, "schema_version": "0.1 (draft)" until the maintainer declares the
format stable, written by default: output.export_json).

The file is read, not computed: every value comes from ComputedData (data_enrichment), in the units of the
report. Conventions: atoms numbered from 1 (as in the report: N°1...); excited states numbered from 1 in the
order of the log; null for a value that does not exist (not computed, not in the log). The 3D grids are not
written (their pictures are in the folder); "pictures" lists them, with the iso-value of each iso-surface
picture and its unit in "isovalue_unit" (it depends on the kind of picture), since 10/12/2026.
"""
import json
import math
import os

import numpy as np

from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.utility_services.parameters import GAUGE_DISAGREEMENT_THRESHOLD
from quchemreport.utility_services.units import (DEBYE_PER_EBOHR, KCAL_MOL_PER_HARTREE, NM_PER_CM, PM_PER_BOHR,
                                                 ev_from_cm1_cclib)

SCHEMA_VERSION = "0.1 (draft)"


def _plain(value):
    """JSON-able copy: numpy scalars and arrays as Python numbers and lists, NaN as null."""
    if value is None or isinstance(value, (bool, str)):
        return value
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return None if not math.isfinite(float(value)) else float(value)
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    return str(value)


def _at(values, k):
    """values[k], or None when values is missing or too short."""
    return values[k] if values is not None and k < len(values) else None


def _excited_states(cd: ComputedData, i: int, optimized: bool = False):
    """The excited states of log i: energies, strengths, charge-transfer indices, selection."""
    es = cd.results.excited_states
    energies = es.et_energies[i]
    if not energies:
        return None
    derived = cd.derived.optimized_excited_states if optimized else cd.derived.excited_states
    selected = set(cd.derived.excited_states.selected_indices[i] or []) if not optimized else set()
    reasons = (cd.derived.excited_states.selection_reasons[i] or {}) if not optimized else {}
    out = []
    for k, cm1 in enumerate(energies):
        out.append({
            "number": k + 1,
            "symmetry": _at(es.et_sym[i], k),
            "energy_cm1": cm1,
            "energy_eV": float(ev_from_cm1_cclib(cm1)),
            "wavelength_nm": NM_PER_CM / cm1 if cm1 else None,
            "oscillator_strength": _at(es.et_oscs[i], k),
            "rotatory_strength_length_1e-40_cgs": _at(es.et_rot[i], k),
            "s2": _at(es.et_s2[i], k),
            "transition_dipole_log_ebohr": _at(es.et_eldips[i], k),
            "lambda": _at(derived.Tozer_lambda[i], k),
            "d_ct_pm": _at(derived.d_ct[i], k),
            "q_ct_e": _at(derived.q_ct[i], k),
            # completeness of the printed amplitudes, sum X^2 - sum Y^2 (nto.amplitude_norm; sum X^2 when
            # no Y is printed, which overstates it in full TD-DFT); null without coefficients (ORCA
            # without TDA). Named sum_x2_printed (sum X^2) until 10/12/2026
            "amplitude_norm_printed": _at(cd.derived.excited_states.amplitude_norms[i], k),
            # dissymmetry factors g = 4 R / D of the states with a transition density, chiral molecule
            # (excited_states.add_dissymmetry; F-SCI-3, 15/12/2026)
            "dissymmetry_factor_length": (_at(derived.transition_dipoles[i], k) or {}).get("dissymmetry_length"),
            "dissymmetry_factor_velocity": (_at(derived.transition_dipoles[i], k) or {}).get("dissymmetry_velocity"),
            "selected": (k in selected) if not optimized else None,
            "selection_reasons": reasons.get(k) if not optimized else None,
        })
    return out


def _chiroptical_spectra(cd: ComputedData, i: int):
    """Gauge of the CD and CPL spectra of a log and whether the two gauges disagree (audit finding F-SCI-3,
    15/12/2026; chiroptics.spectrum_rotatory_strengths and gauge_disagreement); None without rotatory strengths.
    gauges_disagree: null when the other gauge is missing, else whether the CD or CPL measure reaches the
    threshold."""
    es = cd.derived.excited_states
    gauge = es.spectrum_gauge[i]
    if gauge is None:
        return None
    cd_value = es.gauge_disagreement[i]
    cpl_value = cd.derived.optimized_excited_states.CPL_gauge_disagreement[i]
    flags = [f for f in (es.CD_gauges_disagree[i], cd.derived.optimized_excited_states.CPL_gauges_disagree[i])
             if f is not None]
    where = es.gauge_disagreement_cm[i]
    return {
        "gauge": gauge,
        "drawn": bool(es.chiroptical[i]),
        "cd_gauge_disagreement": cd_value,
        "cd_gauge_disagreement_nm": NM_PER_CM / where if where else None,
        "cpl_gauge_disagreement": cpl_value,
        "gauge_disagreement_threshold": GAUGE_DISAGREEMENT_THRESHOLD,
        "gauges_disagree": any(flags) if flags else None,
    }


def _log_entry(cd: ComputedData, i: int):
    """Everything of one model (step of a log file)."""
    g, w, f = cd.comp_details.general, cd.results.wavefunction, cd.results.freq
    moments = w.moments[i]
    w_spin = cd.derived.wavefunction.spin_states[i]
    entry = {
        "file": cd.metadata.log_files[i],
        "reference": i == cd.metadata.ref_log_file_idx,
        "job_type": g.job_type[i],
        "program": g.package,
        "program_version": g.package_version[i],
        "method": g.last_theory[i],
        "functional": g.functional[i],
        "dispersion": g.dispersion[i],
        "basis_set": g.basis_set_name[i],
        "basis_functions": g.basis_set_size[i],
        "integration_grid": g.integration_grid[i],
        "ri": g.ri[i],
        "auxiliary_basis_sets": g.auxiliary_basis_sets[i],
        "solvent": g.solvent[i],
        "charge": cd.molecule.charges[i],
        "multiplicity": cd.molecule.multiplicity[i],
        "total_energy_hartree": w.total_molecular_energy[i],
        "total_energy_method": w.total_energy_method[i],
        "scf_s2": w_spin.s2 if w_spin else None,
        "scf_s2_pure_spin_state": w_spin.pure_s2 if w_spin else None,
        "homo_index_0based": w.homo_indexes[i],
        "orbital_energies_eV": w.MO_energies[i],
        "nuclear_repulsion_energy_hartree": cd.results.geometry.nuclear_repulsion_energy_from_xyz[i],
        "optimization_converged": cd.results.geometry.OPT_DONE[i],
        "dipole_moment_debye": moments[1] if moments is not None and len(moments) > 1 else None,
        "frequencies_cm1": f.vibrational_freq[i],
        "ir_intensities_km_mol": f.vibrational_int[i],
        "temperature_K": cd.comp_details.freq.temperature[i],
        # conventions of the thermochemistry (F-SCI-5): the values below hold only with them
        "pressure_atm": cd.comp_details.freq.pressure[i],
        "rotational_symmetry_number": cd.comp_details.freq.rotational_symmetry_number[i],
        "thermochemistry_point_group": cd.comp_details.freq.point_group[i],
        "vibrational_entropy_model": cd.derived.thermochemistry.vibrational_entropy_model[i],
        "vibrational_entropy_reference_frequency_cm1": cd.comp_details.freq.vibrational_entropy_reference_frequency[i],
        # frequency scale factors applied by the program (F-SCI-5, 19/12/2026; "frequencies_scaled": false until then):
        # to its thermochemistry, and already in "frequencies_cm1"; 1.0 when not scaled, null when not printed
        "thermochemistry_frequency_scale_factor": cd.comp_details.freq.thermochemistry_frequency_scale_factor[i],
        "frequencies_scale_factor": cd.comp_details.freq.vibfreqs_scale_factor[i],
        "solution_standard_state_correction_hartree": cd.derived.thermochemistry.solution_standard_state_correction[i],
        "geometry_rotational_symmetry_number": cd.derived.thermochemistry.geometry_symmetry_number[i],
        "symmetry_free_energy_shift_hartree": cd.derived.thermochemistry.symmetry_free_energy_shift[i],
        "low_frequencies_cm1": cd.derived.thermochemistry.low_frequencies[i],
        "thermochemistry_scale_factor_user": cd.derived.thermochemistry.thermochemistry_scale_factor,
        "ir_scale_factor_user": cd.derived.thermochemistry.IR_scale_factor,
        "scaled_zero_point_energy_hartree": cd.derived.thermochemistry.scaled_zero_point_energy[i],
        "scaled_electronic_thermal_energy_hartree": cd.derived.thermochemistry.scaled_electronic_thermal_energy[i],
        "scaled_enthalpy_hartree": cd.derived.thermochemistry.scaled_enthalpy[i],
        "scaled_entropy_hartree_per_K": cd.derived.thermochemistry.scaled_entropy[i],
        "scaled_free_energy_hartree": cd.derived.thermochemistry.scaled_free_energy[i],
        "scaled_frequencies_cm1": cd.derived.thermochemistry.scaled_frequencies[i],
        # why the factor of the user is not applied (rule (i): the program scaled the log, or does not say), why the
        # entropy and G are not recomputed; null otherwise
        "scale_factor_not_applied": cd.derived.thermochemistry.scale_factor_not_applied[i],
        "scaled_entropy_not_recomputed": cd.derived.thermochemistry.entropy_not_scaled[i],
        "ir_scale_factor_not_applied": cd.derived.thermochemistry.IR_scale_factor_not_applied[i],
        "zero_point_energy_hartree": f.zero_point_energy[i],
        "electronic_thermal_energy_hartree": f.electronic_thermal_energy[i],
        "enthalpy_hartree": f.enthalpy[i],
        "free_energy_hartree": f.free_energy[i],
        "entropy_hartree_per_K": f.entropy[i],
        "excited_states_method": cd.comp_details.excited_states.method[i],
        "excited_states_solvation": cd.comp_details.excited_states.solvation[i],
        "chiroptical_spectra": _chiroptical_spectra(cd, i),
        "excited_states": _excited_states(cd, i),
    }
    if cd.derived.optimized_excited_states.Tozer_lambda[i] is not None:
        entry["optimized_excited_states"] = _excited_states(cd, i, optimized=True)
    return entry


def _reactivity(cd: ComputedData):
    w = cd.results.wavefunction
    if w.A is None and w.I is None:
        return None
    return {
        "electron_affinity_eV": w.A, "ionization_potential_eV": w.I, "electronegativity_eV": w.Chi,
        "hardness_eV": w.Eta, "electrophilicity_eV": w.Omega, "electron_flow": w.DeltaN,
        "convention": "eta = I - A, omega = chi^2 / 2 eta, DeltaN = chi / eta (Parr, Szentpaly, Liu 1999)",
        "condensed_fukui_mulliken": {"f_plus": w.condensed_fplus_mulliken, "f_minus": w.condensed_fminus_mulliken,
                                     "dual": w.condensed_dual_mulliken},
        "condensed_fukui_hirshfeld": {"f_plus": w.condensed_fplus_hirshfeld, "f_minus": w.condensed_fminus_hirshfeld,
                                      "dual": w.condensed_dual_hirshfeld},
        # N-electron system of each difference (role N, 20/12/2026)
        "neutral_file": {"electron_affinity": cd.derived.reactivity.anion_neutral_log_file,
                         "ionization_potential": cd.derived.reactivity.cation_neutral_log_file},
    }


def _mep_extrema(cd: ComputedData):
    extrema = cd.derived.wavefunction.MEP_maps.surface_extrema
    if extrema is None:
        return None
    return [{"group": e.group, "kind": e.kind, "value_hartree_per_e": e.value,
             "value_kcal_mol": e.value * KCAL_MOL_PER_HARTREE,
             # a list since 15/12/2026 (known error 1.15: an extremum equidistant from several atoms, numbered
             # from 1); "nearest_atom", one number, until then
             "nearest_atoms": [i + 1 for i in e.atoms],
             "distance_pm": e.distance * PM_PER_BOHR, "position_bohr": e.position,
             "multiplicity": e.multiplicity, "ring": e.ring} for e in extrema]


def _phosphorescence(cd: ComputedData):
    out = []
    for i, p in enumerate(cd.derived.optimized_excited_states.phosphorescence):
        if p:
            out.append({"file": cd.metadata.log_files[i], "state": p.state,
                        "sublevels": [{"energy_cm1": s.energy, "wavelength_nm": NM_PER_CM / s.energy,
                                       "oscillator_strength": s.fosc, "radiative_rate_s-1": s.k_r}
                                      for s in p.sublevels],
                        "mean_radiative_rate_s-1": p.k_r, "radiative_lifetime_s": p.lifetime,
                        "convention": "Strickler-Berg eq. 1, narrow band, refractive index 1"})
    return out or None


def _relaxed_states(cd: ComputedData):
    """Energies of the optimized excited states (data_enrichment.relaxed_states; F-SCI-6, 17/12/2026): null with its
    reason in "not_given" when the log files do not allow it."""
    states = cd.derived.optimized_excited_states.relaxed_states
    if not states:
        return None
    return {
        "states": [{"state": s.state, "file": s.log_file, "method": s.method, "solvent": s.solvent,
                    "solvent_model": s.solvent_model, "vertical_absorption_solvent": s.absorption_regime,
                    "vertical_emission_solvent": s.emission_regime, "vertical_emission_file": s.emission_log_file,
                    "vertical_absorption_eV": s.vertical_absorption, "vertical_absorption_file": s.absorption_log_file,
                    "adiabatic_eV": s.adiabatic, "zero_zero_eV": s.zero_zero,
                    # logs of the ground state chosen per role (20/12/2026)
                    "ground_state_file": s.ground_state_log_file, "ground_state_zero_point_energy_file": s.ground_state_zpe_log_file,
                    "zero_zero_frequency_scale_factors": list(s.zero_zero_scale_factors) if s.zero_zero_scale_factors else None,
                    "vertical_emission_eV": s.vertical_emission,
                    "stokes_shift_eV": s.stokes_shift, "fluorescence_rate_s-1": s.k_r,
                    "radiative_lifetime_s": s.lifetime, "not_given": s.reasons} for s in states],
        "adiabatic_s1_t1_gap_eV": cd.derived.optimized_excited_states.s1_t1_gap,
        "convention": "adiabatic: E_Sn(R_Sn) - E_S0(R_S0); 0-0: adiabatic plus the difference of the harmonic zero-point "
                      "energies of the programs, with their frequency scale factors in zero_zero_frequency_scale_factors "
                      "(ground state, excited state); Stokes shift: vertical absorption - vertical emission; fluorescence "
                      "rate: Strickler-Berg eq. 1, narrow band, refractive index 1",
    }


def _nto(cd: ComputedData):
    out = []
    for i, states in enumerate(cd.derived.excited_states.nto_pairs):
        for s in states or []:
            out.append({"file": cd.metadata.log_files[i], "state": s.state, "amplitude_norm": s.x_norm,
                        "complete": s.complete, "pair_weights": [p.weight for p in s.pairs]})
    return out or None


# Unit of the iso-value of each kind of picture (data_enrichment.isovalues.ORBITAL_KINDS: bohr^-3/2)
ISOVALUE_UNITS = {"MO": "bohr^-3/2", "NTO": "bohr^-3/2", "EDD": "e/bohr^3", "transition_density": "e/bohr^3",
                  "fukui": "e/bohr^3"}


def _pictures(pictures: PictureManifest | None):
    """Every picture of the report (PictureManifest): its views and, for an iso-surface picture, the
    iso-value, how it was chosen and the share it encloses (audit point E1, commit 5, 10/12/2026: the
    numbers of the captions, not in the JSON before). None when no picture was drawn (no manifest)."""
    if pictures is None:
        return None
    out = []
    for name in sorted(f for f in pictures.files if not f.endswith("_cam2.png")):
        entry = {"file": name, "views": pictures.views(name)}
        iso = pictures.isovalues.get(name)
        if iso is not None:
            entry.update({"kind": iso.kind, "isovalue": iso.value, "isovalue_unit": ISOVALUE_UNITS.get(iso.kind),
                          "isovalue_mode": iso.mode, "enclosed_share": iso.share})
        out.append(entry)
    return out


def results(cd: ComputedData, warnings=(), pictures: PictureManifest | None = None):
    """The dict written as JSON (see the module docstring); pictures: the manifest of the pictures stage."""
    ref = cd.metadata.ref_log_file_idx
    coords = cd.results.geometry.elements_3D_coords[ref] if ref is not None else None
    molecule = {
        "formula": cd.molecule.formula, "inchi": cd.molecule.inchi, "smiles": cd.molecule.smiles,
        "monoisotopic_mass_Da": cd.molecule.monoisotopic_mass,
        "charge": _at(cd.molecule.charges, ref), "multiplicity": _at(cd.molecule.multiplicity, ref),
        "atomic_numbers": _at(cd.molecule.atoms_Z, ref),
        "geometry_angstrom": np.asarray(coords, dtype=float).reshape(-1, 3) if coords is not None else None,
        # the charges are those of the reference only (data_enrichment.compute)
        "charges_e": {"mulliken": cd.results.wavefunction.Mulliken_partial_charges,
                      "hirshfeld": cd.results.wavefunction.Hirshfeld_partial_charges,
                      "cm5": cd.results.wavefunction.CM5_partial_charges},
    }
    data = {
        "schema_version": SCHEMA_VERSION,
        "molecule": molecule,
        "logs": [_log_entry(cd, i) for i in range(len(cd.metadata.log_files))],
        "reactivity": _reactivity(cd),
        "mep_extrema": _mep_extrema(cd),
        "natural_transition_orbitals": _nto(cd),
        "relaxed_excited_states": _relaxed_states(cd),
        "phosphorescence": _phosphorescence(cd),
        "pictures": _pictures(pictures),
        # rule of the iso-values of each kind of picture (output.isovalues): value, and the bounds of the
        # share of psi^2 (orbitals) or |f| (densities) enclosed beyond which the bound is used
        "isovalue_rules": ({kind: {"value": r.value, "unit": ISOVALUE_UNITS.get(kind), "min_share": r.min_share,
                                   "max_share": r.max_share} for kind, r in pictures.rules.items()}
                           if pictures is not None else None),
        "spectrum_fwhm_cm1": cd.metadata.spectrum_fwhm,
        # status of each section with its reason (data_enrichment.section_status, audit point B3)
        "section_status": [{"section": s.section, "status": s.status, "reason": s.reason, "log_file": s.log_file}
                           for s in cd.derived.section_status or []],
        "warnings": list(warnings),
        "provenance": cd.metadata.provenance,
    }
    return _plain(data)


def write_results_json(cd: ComputedData, name: str, warnings=(), pictures: PictureManifest | None = None) -> str:
    """Write <output_dir>/<name>_results.json and return its path."""
    path = os.path.join(cd.metadata.output_dir, f"{name}_results.json")
    with open(path, "w") as fd:
        json.dump(results(cd, warnings, pictures), fd, indent=1, allow_nan=False)
    return path
