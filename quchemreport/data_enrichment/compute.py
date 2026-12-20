"""Computations of the report: everything that is not read directly in the log files.

compute_data fills a ComputedData object from the parsed models and the conformity results,
running only the computations needed by the outputs asked in the YAML file (ComputeFlags):
labels and grids of the requested molecular orbitals, molecular electrostatic potential and
its extrema on the molecular surface, population analysis, conceptual DFT indices and Fukui
functions, spectra, transitions, electron density differences and natural transition orbitals
of the excited states and of the optimized excited states.

Grids are computed on the model chosen by the conformity tests (``data_for_discretization``):
the reference, or a log at the same geometry that has the basis set and the MO coefficients.
When no log has them, the grid outputs are skipped with a warning. Grids use a step of
GRID_STEP (0.075 bohr) and settings.nproc threads (resources.nproc, 20 when omitted).

Naming of the single points used for the Fukui functions: "SP plus" is the system with one
more electron (N+1, the anion of a neutral molecule), used for f+; "SP minus" the system with
one electron less (N-1, the cation), used for f-.

This module runs the computations in order (compute_data) and gathers the values of the logs
(extract_simple_data); the computations are in the modules of the same package (step 7 of the
review, 04/12/2026): molecule, wavefunction, reactivity, excited_states,
optimized_excited_states (also the energies of the optimized states).
"""

import os
from typing import Any, Dict, List, Optional, Union
import numpy as np
from quchemreport.config.config import Config
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.utility_services.computed_data import ComputedData, init_computed_data
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services import molecule_graph
from quchemreport.utility_services.validated_data import ValidatedData
from quchemreport.utility_services.settings import Settings
from quchemreport.utility_services.parameters import (GRID_STEP)
from quchemreport.data_enrichment.excited_states import (
    checked_print_cutoff,
    printing_limits,
    compute_excited_states,
    compute_amplitude_norms,
    compute_velocity_rotatory_strengths)
from quchemreport.data_enrichment.chiroptics import compute_chirality
from quchemreport.data_enrichment import isovalues, section_status
from quchemreport.data_enrichment.molecule import compute_molecule_representations, geometry_groups
from quchemreport.data_enrichment.relaxed_states import compute_relaxed_states
from quchemreport.data_enrichment.optimized_excited_states import (
    compute_optimized_excited_states,
    compute_optimized_state_energies)
from quchemreport.data_enrichment.reactivity import compute_reactivity
from quchemreport.data_enrichment.spin_contamination import compute_spin_states
from quchemreport.data_enrichment.thermochemistry import compute_thermochemistry_conventions, scaled_thermochemistry
from quchemreport.data_enrichment.wavefunction import (
    compute_MEP_maps,
    compute_MO_diagrams,
    compute_all_MO_labels_and_indexes,
    compute_population_analysis_indices)
from quchemreport.utility_services import messages


# The number of threads of the grid computations is given to the functions (nproc, from
# settings.Settings.nproc). It was the global variable compute.nproc until 02/12/2026 (review
# step 5), changed by compute_data only when resources.nproc was given: a second report in the
# same process without it kept the value of the first one, and the console said "(default)".



def normalize_et_energies_format(et_energies: Optional[Union[List[float], Dict[str, Any]]]) -> Optional[List[float]]:
    """Excited state energies as a list (cm-1), whatever the format given by cclib.

    cclib gives a list for Gaussian and, for some ORCA versions, a dict of spectra; the
    energies of the absorption spectrum through the electric transition dipoles are taken.

    Returns
    -------
    list of float or None
    """
    # Cases where no et_energies are available
    if et_energies is None:
        return None

    # Case where et_energies is already a list
    if isinstance(et_energies, list):
        return et_energies

    # Case where et_energies is a dictionary corresponding to the ORCA format
    if isinstance(et_energies, dict):
        key = 'ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS'
        if (
            key in et_energies
            and isinstance(et_energies[key], list)
            and et_energies[key]
            and isinstance(et_energies[key][0], list)
        ):
            return et_energies[key][0]

    # Default Case : Return None
    return None


def extract_simple_data(list_data_models: List[LogData], ref_data:LogData, computed_data: ComputedData):
    """Copy the data of the parsed models into ComputedData (one value per model).

    Molecule identity and atomic charges are taken from the reference log (YAML
    ``reference: true``, or the entry chosen by config.Config.choose_reference), which is not
    necessarily the model used for the grids.

    Parameters
    ----------
    list_data_models : list of LogData
    ref_data : LogData
        Reference model.
    computed_data : ComputedData
        Filled in place.
    """
    
    # Extract simple data from the reference logfile
    # Identity of the molecule, once, from the last geometry and the charge of the reference
    # (until 28/11/2026 Open Babel gave it for every step, without the charge of an ion)
    ref_coords = np.asarray(ref_data.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3)
    ids = molecule_graph.identifiers(ref_data.molecule.atoms_Z, ref_coords, ref_data.molecule.charge)
    computed_data.molecule.monoisotopic_mass = ids.monoisotopic_mass
    computed_data.molecule.inchi = ids.inchi
    computed_data.molecule.smiles = ids.smiles
    computed_data.molecule.identifiers_note = ids.note
    computed_data.molecule.formula = ref_data.molecule.formula
    computed_data.comp_details.general.package = ref_data.comp_details.general.package
    computed_data.results.wavefunction.Mulliken_partial_charges = ref_data.results.wavefunction.Mulliken_partial_charges
    computed_data.results.wavefunction.Hirshfeld_partial_charges = ref_data.results.wavefunction.Hirshfeld_partial_charges
    computed_data.results.wavefunction.CM5_partial_charges = ref_data.results.wavefunction.CM5_partial_charges
    
    # Exctract simple data from each logfile
    for i,log in enumerate(list_data_models):
        # Extract metadata
        computed_data.metadata.log_files[i] = log.metadata.log_file
        # Index of the YAML logfile entry (a log file may give several steps/models)
        computed_data.metadata.config_indexes[i] = log.metadata.config_idx
        
        # Extract Molecule Data
        computed_data.molecule.charges[i] = log.molecule.charge
        computed_data.molecule.multiplicity[i] = log.molecule.multiplicity
        computed_data.molecule.atoms_Z[i] = log.molecule.atoms_Z
        computed_data.molecule.atoms_masses[i] = log.molecule.atoms_masses
        computed_data.molecule.connectivity.atom_pairs[i] = log.molecule.connectivity.atom_pairs
        
        # Extract General Computational Details
        computed_data.comp_details.general.job_type[i] = log.comp_details.general.job_type
        computed_data.comp_details.general.package_version[i] = log.comp_details.general.package_version
        computed_data.comp_details.general.last_theory[i] = log.comp_details.general.last_theory
        computed_data.comp_details.general.functional[i] = log.comp_details.general.functional
        computed_data.comp_details.general.dispersion[i] = log.comp_details.general.dispersion
        computed_data.comp_details.general.basis_set_name[i] = log.comp_details.general.basis_set_name
        computed_data.comp_details.general.basis_set_size[i] = log.comp_details.general.basis_set_size
        computed_data.comp_details.general.is_closed_shell[i] = log.comp_details.general.is_closed_shell
        computed_data.comp_details.general.integration_grid[i] = log.comp_details.general.integration_grid
        computed_data.comp_details.general.ri[i] = log.comp_details.general.ri
        computed_data.comp_details.general.auxiliary_basis_sets[i] = log.comp_details.general.auxiliary_basis_sets
        computed_data.comp_details.general.solvent[i] = log.comp_details.general.solvent
        computed_data.comp_details.general.scf_targets[i] = log.comp_details.general.scf_targets
        
        # Extract Geometry Computational Details
        computed_data.comp_details.geometry.geometric_targets[i] = log.comp_details.geometry.geometric_targets
        
        # Extract Frequency Computational Details
        computed_data.comp_details.freq.temperature[i] = log.comp_details.freq.temperature
        computed_data.comp_details.freq.anharmonicity[i] = log.comp_details.freq.anharmonicity
        for name in ("pressure", "rotational_symmetry_number", "point_group", "vibrational_entropy_model",
                     "vibrational_entropy_reference_frequency", "thermochemistry_frequency_scale_factor",
                     "vibfreqs_scale_factor"):
            getattr(computed_data.comp_details.freq, name)[i] = getattr(log.comp_details.freq, name)
    
        # Extract Excited States Computational Details
        computed_data.comp_details.excited_states.nb_et_states[i] = log.comp_details.excited_states.nb_et_states
        computed_data.comp_details.excited_states.method[i] = log.comp_details.excited_states.method
        computed_data.comp_details.excited_states.solvation[i] = log.comp_details.excited_states.solvation
        computed_data.comp_details.excited_states.state_specific[i] = log.comp_details.excited_states.state_specific
        computed_data.comp_details.general.scf_solvation[i] = log.comp_details.general.scf_solvation
        
        # Extract Geometry Results
        computed_data.results.geometry.elements_3D_coords[i] = log.results.geometry.elements_3D_coords
        computed_data.results.geometry.geometric_values[i] = log.results.geometry.geometric_values
        computed_data.results.geometry.nuclear_repulsion_energy_from_xyz[i] = log.results.geometry.nuclear_repulsion_energy_from_xyz
        computed_data.results.geometry.OPT_DONE[i] = log.results.geometry.OPT_DONE

        # Extract Frequency Results
        computed_data.results.freq.vibrational_int[i] = log.results.freq.vibrational_int
        computed_data.results.freq.vibrational_freq[i] = log.results.freq.vibrational_freq
        computed_data.results.freq.vibrational_sym[i] = log.results.freq.vibrational_sym
        computed_data.results.freq.zero_point_energy[i] = log.results.freq.zero_point_energy
        computed_data.results.freq.electronic_thermal_energy[i] = log.results.freq.electronic_thermal_energy
        computed_data.results.freq.enthalpy[i] = log.results.freq.enthalpy
        computed_data.results.freq.free_energy[i] = log.results.freq.free_energy
        computed_data.results.freq.entropy[i] = log.results.freq.entropy
        
        # Extract Excited States Results
        computed_data.results.excited_states.et_sym[i] = log.results.excited_states.et_sym
        computed_data.results.excited_states.et_s2[i] = log.results.excited_states.et_s2
        computed_data.results.excited_states.et_eldips[i] = log.results.excited_states.et_eldips
        computed_data.results.excited_states.et_veldips[i] = log.results.excited_states.et_veldips
        computed_data.results.excited_states.et_magdips[i] = log.results.excited_states.et_magdips
        
        computed_data.results.excited_states.et_energies[i] = normalize_et_energies_format(log.results.excited_states.et_energies)
        computed_data.results.excited_states.et_oscs[i] = log.results.excited_states.et_oscs
        computed_data.results.excited_states.et_rot[i] = log.results.excited_states.et_rot
        computed_data.results.excited_states.et_transitions[i] = log.results.excited_states.et_transitions
        computed_data.results.excited_states.et_deexcitations[i] = log.results.excited_states.et_deexcitations
        computed_data.results.excited_states.soc[i] = log.results.excited_states.soc
        computed_data.comp_details.excited_states.amplitude_print_cutoff[i] = checked_print_cutoff(
            log.comp_details.excited_states.amplitude_print_cutoff, log.results.excited_states.et_transitions,
            log.results.excited_states.et_deexcitations, log.comp_details.general.package, log.metadata.log_file)
        computed_data.comp_details.excited_states.printing_limits[i] = printing_limits(
            computed_data.comp_details.excited_states.amplitude_print_cutoff[i], log.comp_details.general.package)
        
        # Extract Wavefunction Results
        computed_data.results.wavefunction.total_molecular_energy[i] = log.results.wavefunction.total_molecular_energy
        computed_data.results.wavefunction.total_energy_method[i] = log.results.wavefunction.total_energy_method
        computed_data.results.wavefunction.homo_indexes[i] = log.results.wavefunction.homo_indexes
        computed_data.results.wavefunction.MO_energies[i] = log.results.wavefunction.MO_energies
        computed_data.results.wavefunction.moments[i] = log.results.wavefunction.moments


def compute_data(list_data_models: List[LogData], validated_data: ValidatedData, config: Config,
                 compute_flags: ComputeFlags, settings: Settings, step: float = GRID_STEP) -> ComputedData:
    """Run all the computations of the report.

    Parameters
    ----------
    list_data_models : list of LogData
        Parsed models.
    validated_data : ValidatedData
        Conformity results (reference, model used for the grids).
    config : Config
    compute_flags : ComputeFlags
        Computations to run.
    settings : Settings
        Settings of the report (execution_engine.engine.build_settings): nproc, spectrum range.
    step : float, optional
        Grid step (bohr), GRID_STEP by default.

    Returns
    -------
    ComputedData
    """
    nproc = settings.nproc
    messages.info(f"Grid computations with nproc = {nproc}" + (" (resources.nproc)" if config.resources.nproc else " (default)"))
    
    # Init the ComputedData object
    len_logfiles = len(list_data_models)
    computed_data: ComputedData = init_computed_data(len_logfiles)
    
    # Manage output dir
    # folder chosen at launch (execution_engine.output_folder)
    output_dir = config.output.report_folder()
    os.makedirs(output_dir, exist_ok=True)
    computed_data.metadata.output_dir = output_dir
    computed_data.metadata.spectrum_fwhm = config.output.spectrum_fwhm
    
    # Copy idx for reference logfile
    computed_data.metadata.ref_log_file_idx = validated_data.ref_log_file_idx
    computed_data.metadata.reference_automatic = config.reference_automatic
    ref_data = validated_data.data_for_discretization
    
    # Extract and aggregate data from each log file (simple data from the reference log)
    extract_simple_data(list_data_models, list_data_models[validated_data.ref_log_file_idx], computed_data)

    # Energy of the optimized excited states (opt_es, freq_es): no flag, a sum per model
    compute_optimized_state_energies(computed_data, list_data_models, config)
    # Their adiabatic, 0-0 and vertical energies, from the energies of all the logs (F-SCI-6): no flag either
    compute_relaxed_states(computed_data, config, [log.metadata.config_idx for log in list_data_models])

    # Conventions of the thermochemistry (F-SCI-5): no flag, a description per frequency log
    compute_thermochemistry_conventions(computed_data)
    frequencies = config.output.include.frequencies
    scaled_thermochemistry(computed_data, frequencies.thermochemistry_scale_factor, frequencies.IR_scale_factor)

    # Models sharing one geometry (one coordinate table each group): no flag, every report has the
    # section of the atomic coordinates
    geometry_groups(computed_data)
    # Completeness of the printed excitation amplitudes of every state (warning, section status)
    compute_amplitude_norms(computed_data)

    # Duration of each step at debug, in quchemreport.log (messages.timed, audit point E4, 07/12/2026)

    # Compute molecule representations
    if compute_flags.compute_molecule_representations:
        with messages.timed("the molecule representations"):
            compute_molecule_representations(computed_data)
    
    # Compute MO_labels and MO_indexes for the user-defined MO_list
    if compute_flags.compute_all_MO_labels_and_indexes:
        with messages.timed("the MO labels"):
            compute_all_MO_labels_and_indexes(computed_data, list_data_models, config)
    
    # Compute MO Diagram Data
    if compute_flags.compute_MO_diagrams:
        with messages.timed("the MO grids"):
            compute_MO_diagrams(computed_data, ref_data, nproc, step)
    
    precomputed_rho_opt = None
    
    # Compute MEP Maps
    if compute_flags.compute_MEP_maps:
        with messages.timed("the MEP"):
            precomputed_rho_opt = compute_MEP_maps(computed_data, ref_data, nproc, step)

    # Compute indices for the Population Analysis
    if compute_flags.compute_population_analysis_indices:
        compute_population_analysis_indices(computed_data)
    
    # <S^2> of the open-shell logs
    compute_spin_states(computed_data, list_data_models)

    # Compute Reactivity Section
    with messages.timed("the reactivity (CDFT indices, Fukui functions)"):
        compute_reactivity(computed_data, validated_data, ref_data, list_data_models, compute_flags, step, precomputed_rho_opt=precomputed_rho_opt,
                           nproc=nproc)
    
    # Rotatory strengths in the velocity gauge (every log with velocity and magnetic dipoles)
    compute_velocity_rotatory_strengths(computed_data)
    # Chirality of each log from its geometry (CD / CPL, magnetic dipoles), before the excited states
    compute_chirality(computed_data)

    # Compute Excited States
    with messages.timed("the excited states"):
        compute_excited_states(computed_data, list_data_models, ref_data, config, compute_flags, step, settings)

    # Compute Optimized Excited State
    with messages.timed("the optimized excited states"):
        compute_optimized_excited_states(computed_data, list_data_models, ref_data, config, compute_flags, step,
                                         settings)

    # Iso-values of the iso-surface pictures, once every grid is final (the charge transition
    # densities are made in place by chiroptics.transition_dipole); computed while drawing until
    # 09/12/2026 (audit point E1)
    with messages.timed("the iso-values of the pictures"):
        isovalues.picture_isovalues(computed_data, compute_flags, settings.images)
    # NTO: each pair evaluated on the grid of its pictures for its iso-values, then dropped (the
    # pictures stage evaluates it again; isovalues.nto_isovalues, since 10/12/2026)
    if isovalues.nto_pictures_drawn(computed_data, compute_flags):
        with messages.timed("the iso-values of the NTO pictures"):
            isovalues.nto_isovalues(computed_data, settings.images, nproc)

    # Status of each section, with its reason (JSON export and last table of the report; audit point B3)
    section_status.finalize(computed_data, compute_flags, config)
        
    
    return computed_data
