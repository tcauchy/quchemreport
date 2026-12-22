"""ComputedData: everything the pictures and the report need (dataclasses).

data_enrichment.compute.compute_data fills one ComputedData for the report. It mirrors the
LogData sections (``molecule``, ``comp_details``, ``results``) with, for most fields, a list of
one value per parsed model, in the order of the models; ``metadata`` gives the log files and the
reference; ``derived`` holds what is computed for the report (grids, spectra, selections,
indices), most of it for the reference only.

init_computed_data(n) builds an empty ComputedData for n models: list fields become
``[None] * n`` and the other fields None.

Units: the fields copied from LogData have the units given in utility_services.log_data (MO
energies in eV, excitation energies in cm-1, other energies in hartree...); the units of the
fields computed here are given beside them (audit point E4, 07/12/2026). Grids are in bohr.
"""

from dataclasses import dataclass, field, fields, is_dataclass
from typing import Dict, List, Optional, Any, Tuple, Union, get_origin, get_args
import inspect

@dataclass
class Metadata:
    """Log files of the models, index of the reference model, output folder, and index of the
    YAML entry of each model (several models per multi-step log file).
    """
    log_files: List[str]
    ref_log_file_idx: int
    output_dir: str
    # YAML logfiles index of each model (several models per log file for multi-step logs)
    config_indexes: List[Optional[int]]
    # FWHM of the Gaussian bands of the spectra (cm-1), output.spectrum_fwhm
    spectrum_fwhm: Optional[float]
    # provenance of the run (utility_services.provenance.run_provenance, set by the engine; audit
    # point B1, 06/12/2026): the report ends with it
    provenance: Optional[Any]
    # True when no log was marked reference: true (config.Config.choose_reference, 20/12/2026)
    reference_automatic: Optional[bool] = None


@dataclass
class MoleculeConnectivity:
    """Bonds of each model (atom index pairs, both directions)."""
    atom_pairs: List[Optional[List[Tuple[int, int]]]]
    # bond_orders: List[Optional[List[int]]]


@dataclass
class Molecule:
    """Charges, multiplicities and atoms of each model; identity of the molecule."""
    charges: List[Optional[int]]
    multiplicity: List[Optional[int]]
    atoms_Z: List[Optional[List[int]]]
    # masses of the atoms used by the program, u (log_data.Molecule.atoms_masses)
    atoms_masses: List[Optional[List[float]]]
    # u (Da), most abundant isotope of each atom, electrons of an ion removed
    monoisotopic_mass: Optional[float]
    inchi: Optional[str]
    smiles: Optional[str]
    # Why the InChI and the SMILES are missing (molecule_graph.identifiers), else None
    identifiers_note: Optional[str]
    connectivity: MoleculeConnectivity
    formula: Optional[str]


@dataclass
class GeneralCompDetails:
    """Computational details of each model (see log_data.CompDetailsGeneral)."""
    job_type: List[Optional[List[str]]]
    package: Optional[str]
    package_version: List[Optional[str]]
    last_theory: List[Optional[str]]
    functional: List[Optional[str]]
    dispersion: List[Optional[str]]
    basis_set_name: List[Optional[str]]
    basis_set_size: List[Optional[str]]
    is_closed_shell: List[Optional[bool]]
    integration_grid: List[Optional[str]]
    ri: List[Optional[Dict[str, str]]]
    auxiliary_basis_sets: List[Optional[List[str]]]
    solvent: List[Optional[str]]
    scf_solvation: List[Optional[str]]      # log_data.CompDetailsGeneral.scf_solvation
    scf_targets: List[Optional[List[List[float]]]]


@dataclass
class GeometryCompDetails:
    """Optimization targets of each model."""
    geometric_targets: List[Optional[List[float]]]


@dataclass
class FrequencyCompDetails:
    """Frequency options of each model."""
    temperature: List[Optional[float]]
    anharmonicity: List[Optional[List[List[float]]]]
    # conventions of the thermochemistry as the program states them (log_data.CompDetailsFreq)
    pressure: List[Optional[float]]
    rotational_symmetry_number: List[Optional[int]]
    point_group: List[Optional[str]]
    vibrational_entropy_model: List[Optional[str]]
    vibrational_entropy_reference_frequency: List[Optional[float]]
    thermochemistry_frequency_scale_factor: List[Optional[float]]
    vibfreqs_scale_factor: List[Optional[float]]


@dataclass
class PrintingLimits:
    """What the printing cutoff of the excitation amplitudes of a log makes approximate
    (data_enrichment.excited_states.printing_limits; Thomas Cauchy, 14/12/2026).

    Attributes
    ----------
    cutoff : float
        Printing cutoff of the log as the program states it (checked_print_cutoff): |c| for Gaussian, the
        weight c^2 for ORCA (tprint).
    quantity : str
        "abs" (|c|) or "weight" (c^2).
    package : str
        cclib package name in lower case ("gaussian", "orca"): what prints every amplitude
        (parameters.PRINT_EVERY_AMPLITUDE).
    values : bool
        The density differences, Lambda, d_CT, q_CT, the completeness norm and the NTO are approximate
        (|c| cutoff above parameters.PRINTED_AMPLITUDE_VALUES_CUTOFF).
    transition_density : bool
        The transition densities are approximate (|c| cutoff above
        parameters.PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF).
    """
    cutoff: float
    quantity: str
    package: str
    values: bool
    transition_density: bool


@dataclass
class ExcitedStatesCompDetails:
    """Number of excited states of each model, the printing cutoff of their amplitudes
    (data_enrichment.excited_states.checked_print_cutoff), what it makes approximate (printing_limits:
    None when nothing, or without amplitudes) and the linear-response method (method)."""
    nb_et_states: List[Optional[int]]
    amplitude_print_cutoff: List[Optional[Any]]
    printing_limits: List[Optional[PrintingLimits]]
    # linear-response method of the excited states (cclib metadata excited_states_method: TD-DFT, RPA, TDA,
    # CIS, ...), None when cclib does not say; it chooses the gauge of the CD and CPL spectra
    # (chiroptics.spectrum_rotatory_strengths, audit finding F-SCI-3)
    method: List[Optional[str]]
    # solvent in equilibrium with the excited state or not (log_data.CompDetailsExcitedStates.solvation)
    solvation: List[Optional[str]]
    # energy of one state with the solvent polarized by its density (log_data.CompDetailsExcitedStates.state_specific)
    state_specific: List[Optional[Dict[str, Any]]]


@dataclass
class ComputationDetails:
    """``comp_details``: general, geometry, frequency and excited state details."""
    general: GeneralCompDetails
    geometry: GeometryCompDetails
    freq: FrequencyCompDetails
    excited_states: ExcitedStatesCompDetails


@dataclass
class GeometryResults:
    """Coordinates (Angstrom), nuclear repulsion energies and optimization data of each model."""
    elements_3D_coords: List[Optional[List[float]]]
    geometric_values: List[Optional[List[List[float]]]]
    nuclear_repulsion_energy_from_xyz: List[Optional[float]]
    OPT_DONE: List[Optional[bool]]


@dataclass
class FrequencyResults:
    """Frequencies, intensities, symmetries and thermochemistry of each model."""
    vibrational_int: List[Optional[List[float]]]
    vibrational_freq: List[Optional[List[float]]]
    vibrational_sym: List[Optional[List[str]]]
    zero_point_energy: List[Optional[float]]
    electronic_thermal_energy: List[Optional[float]]
    enthalpy: List[Optional[float]]
    free_energy: List[Optional[float]]
    entropy: List[Optional[float]]


@dataclass
class ExcitedStatesResults:
    """Excited state energies, strengths, amplitudes and dipoles of each model."""
    et_sym: List[Optional[List[str]]]
    # <S^2> of the states of an open-shell reference (None for closed shells)
    et_s2: List[Optional[List[float]]]
    et_energies: List[Optional[List[float]]]
    et_oscs: List[Optional[List[float]]]
    et_rot: List[Optional[List[Any]]]
    et_transitions: List[Optional[List[Any]]]
    # de-excitation amplitudes Y (occupied, virtual, Y) when printed (scanlog.split_deexcitations)
    et_deexcitations: List[Optional[List[Any]]]
    et_eldips: List[Optional[List[List[float]]]]
    et_veldips: List[Optional[List[List[float]]]]
    et_magdips: List[Optional[List[List[float]]]]
    # Spin-orbit coupling results (ORCA, parser_engine.orca_soc), per model
    soc: List[Optional[Any]]


@dataclass
class WavefunctionResults:
    """Total energies, HOMO indexes and MO energies of each model; atomic charges and
    conceptual DFT indices (global indices and condensed Fukui functions) of the reference.
    """
    total_molecular_energy: List[Optional[float]]
    total_energy_method: List[Optional[str]]
    # hartree, models of types opt_es / freq_es only: energy E_Sn(R_Sn) of the optimized excited
    # state n (excited_state_number) at its own geometry; total_molecular_energy of these models is
    # the ground state at that geometry, E_S0(R_Sn)
    # (data_enrichment.optimized_excited_states.compute_optimized_state_energies)
    optimized_state_energy: List[Optional[float]]
    homo_indexes: List[Optional[List[int]]]
    MO_energies: List[Optional[List[List[float]]]]
    # Mulliken, Hirshfeld and CM5 charges of the reference, e per atom
    Mulliken_partial_charges: Optional[List[float]]
    Hirshfeld_partial_charges: Optional[List[float]]
    CM5_partial_charges: Optional[List[float]]
    moments: List[Optional[List[List[float]]]]
    # conceptual DFT of the reference (data_enrichment.conceptual_dft): A, I, Chi, Eta, Omega in
    # eV; DeltaN in electrons (no unit, Chi / Eta); condensed Fukui indices in e per atom
    A: Optional[float]
    I: Optional[float]
    Chi: Optional[float]
    Eta: Optional[float]
    Omega: Optional[float]
    DeltaN: Optional[float]
    condensed_fplus_hirshfeld: Optional[List[float]]
    condensed_fminus_hirshfeld: Optional[List[float]]
    condensed_dual_hirshfeld: Optional[List[float]]
    condensed_fplus_mulliken: Optional[List[float]]
    condensed_fminus_mulliken: Optional[List[float]]
    condensed_dual_mulliken: Optional[List[float]]


@dataclass
class Results:
    """``results``: geometry, frequency, excited state and wavefunction results."""
    geometry: GeometryResults
    freq: FrequencyResults
    excited_states: ExcitedStatesResults
    wavefunction: WavefunctionResults


@dataclass
class MoleculeDerivedData:
    """Group of each model by molecular topology (pictures of the different topologies), and the
    groups of models sharing one geometry (coordinate tables)."""
    topology_groups: List[Optional[int]]
    # indexes of the models with the same geometry, the group of the reference first
    # (data_enrichment.molecule.geometry_groups; computed by the report until 10/12/2026, audit point E1)
    geometry_groups: Optional[List[List[int]]] = None


@dataclass(frozen=True)
class Isovalue:
    """Iso-value of one iso-surface picture (data_enrichment.isovalues.isovalue; class moved here
    from data_enrichment.isovalues on 09/12/2026, audit point E1, so that the iso-values are
    results stored beside their grids).

    value : float or None
        The common iso-value c (surfaces at +c and -c); None for a zero field.
    mode : str
        "fixed" (the value of the rule), "min_share" or "max_share" (the bound was applied), or
        "zero" (largest absolute value below parameters.ZERO_FIELD: no surface).
    share : float
        Share of the weights (psi^2 or |f|) enclosed by the surfaces, 0-1.
    kind : str
        Kind of picture (MO, NTO, EDD, transition_density, fukui), for the labels.
    """
    value: Optional[float]
    mode: str
    share: float
    kind: str = ""


@dataclass
class MODiagramsComputedData:
    """MO grids of one spin (alpha, beta or restricted): labels, voxels and grid axes (bohr)."""
    spin: str
    labels: List[str]
    # MO values on the grid, bohr^-3/2
    discretized_MO_voxels: Any
    grid_X: Any
    grid_Y: Any
    grid_Z: Any
    # Iso-value of the picture of each orbital (data_enrichment.isovalues.picture_isovalues; computed
    # while drawing until 09/12/2026, audit point E1)
    isovalues: Optional[List[Isovalue]] = None


@dataclass
class MODiagramsDerivedData:
    """MO grids of the reference: alpha and beta (unrestricted) or restricted."""
    alpha: Optional[MODiagramsComputedData]
    beta: Optional[MODiagramsComputedData]
    restricted: Optional[MODiagramsComputedData]


@dataclass
class MOAnalysisDerivedData:
    """Labels (homo, lumo+1...) and indexes of the requested MO of each model, and the MO grids."""
    MO_labels: List[Optional[List[List[str]]]]
    MO_indexes: List[Optional[List[List[int]]]]
    MO_diagrams: MODiagramsDerivedData
    # per model, per spin: the groups (sorted indexes) of the requested orbitals that are degenerate
    # with others (data_enrichment.wavefunction.degenerate_groups; computed by the report until
    # 10/12/2026, audit point E1); None without energies or requested orbitals
    degenerate_groups: List[Optional[List[List[List[int]]]]] = None


@dataclass
class MEPExtremum:
    """One local minimum or maximum of the MEP on the molecular surface (data_enrichment.mep_surface:
    computed as dicts, stored as MEPExtremum by mep_surface.as_extrema; a dict until 08/12/2026, audit
    point E2).

    Attributes
    ----------
    kind : str
        "min" or "max".
    value : float
        MEP at the extremum (hartree/e).
    position : list of float
        Point of the surface (bohr).
    atom : int
        Index of the nearest nucleus (0-based); the first of atoms.
    atoms : list of int
        Indices of the nearest nuclei (0-based, sorted): more than one when the extremum is equidistant
        from several of them, within half a grid step (mep_surface.NEAREST_ATOM_TIE; known error 1.15,
        15/12/2026).
    distance : float
        Distance to the nearest nucleus (bohr).
    direction : list of float
        Unit vector from that nucleus (to place the marker outside the surface).
    prominence : float
        Topological prominence of its group (hartree/e).
    group, multiplicity : int
        Number of its group of equivalent extrema (shared by its members, as in the table and the
        picture) and number of members.
    ring : bool
        An extremum all around the axis of a linear molecule (mep_surface.merge_rings).
    """
    kind: str
    value: float
    position: List[float]
    atom: int
    atoms: List[int]
    distance: float
    direction: List[float]
    prominence: float
    group: int
    multiplicity: int
    ring: bool = False


@dataclass
class MEPMapsDerivedData:
    """Molecular electrostatic potential of the reference: density and MEP on the grid (bohr,
    atomic units), extrema of the MEP on the density isosurface (mep_surface), isovalue of
    that surface, and half-width of the colour scale of the picture (from the charge).
    """
    # electron density, e/bohr^3; MEP, hartree/e; grid axes, bohr
    rho_voxels: Optional[Any]
    MEP_voxels: Optional[Any]
    grid_X: Optional[Any]
    grid_Y: Optional[Any]
    grid_Z: Optional[Any]
    # Local extrema of the MEP on the density isosurface (data_enrichment.mep_surface): isovalue
    # in e/bohr^3; extrema with value and prominence in hartree/e, positions in bohr
    surface_isovalue: Optional[float]
    surface_extrema: Optional[List[MEPExtremum]]
    # Half-width of the fixed colour scale of the MEP picture (hartree/e), from the charge
    color_range: Optional[float]


@dataclass
class PopAnalysisDerivedData:
    """Mean and standard deviation of each charge model, and atoms whose charge deviates."""
    # e
    Mulliken_mean: Optional[float]
    Mulliken_std: Optional[float]
    Hirshfeld_mean: Optional[float]
    Hirshfeld_std: Optional[float]
    CM5_partial_mean: Optional[float]
    CM5_partial_std: Optional[float]
    indices: Optional[List[int]]


@dataclass
class SpinState:
    """<S^2> of the SCF determinant of an open-shell model (data_enrichment.spin_contamination)."""
    log_file: str
    multiplicity: int
    s2: float                 # no unit, without spin projection
    pure_s2: float            # S(S+1)
    contaminated: bool        # farther than spin_contamination.S2_CONTAMINATION from S(S+1)


@dataclass
class WavefunctionDerivedData:
    """Derived wavefunction data: MO analysis, MEP maps, population analysis, spin states."""
    MO_analysis: MOAnalysisDerivedData
    MEP_maps: MEPMapsDerivedData
    pop_analysis: PopAnalysisDerivedData
    # one per model; None for a closed shell or a log that does not print <S^2>
    spin_states: List[Optional[SpinState]]


@dataclass
class FukuiData:
    """Grid of one Fukui function (f+, f- or dual descriptor) and its axes."""
    # density difference, e/bohr^3 (f+ = rho(N+1) - rho(N), f- = rho(N) - rho(N-1), dual
    # descriptor = f+ - f-); grid axes, bohr
    voxels: Any
    grid_X: Any
    grid_Y: Any
    grid_Z: Any
    # Iso-value of its picture (data_enrichment.isovalues.picture_isovalues, audit point E1)
    isovalue: Optional[Isovalue] = None


@dataclass
class FukuiFunctionsDerivedData:
    """Fukui functions of the reference (from the cation and anion single points)."""
    f_plus: Optional[FukuiData]
    f_minus: Optional[FukuiData]
    dual_descriptor: Optional[FukuiData]


@dataclass
class ReactivityDerivedData:
    """Derived reactivity data (Fukui functions, spin states of the ions used)."""
    fukui_functions: FukuiFunctionsDerivedData
    # single points behind A (N+1 electrons) and I (N-1); None: no ion, or a closed shell
    anion_spin: Optional[SpinState]
    cation_spin: Optional[SpinState]
    # N-electron system of A and of I (reactivity.n_electron_system, 20/12/2026); None: no ion, or none usable
    anion_neutral_log_file: Optional[str] = None
    cation_neutral_log_file: Optional[str] = None


@dataclass
class NTOPair:
    """One pair of natural transition orbitals (data_enrichment.nto.build_nto_pairs; a dict until
    08/12/2026, audit point E2).

    Attributes
    ----------
    spin : str
        "restricted", "alpha" or "beta".
    weight : float
        sigma^2 over the sum of all the pairs of the state (0 to 1).
    hole, electron : numpy.ndarray
        AO coefficients of the hole and electron orbitals (basis of the reference).
    isovalues : tuple of Isovalue, or None
        Iso-values of the hole and electron pictures (data_enrichment.isovalues.nto_isovalues, on
        the grid of the pictures); None when the NTO pictures are not drawn. Since 10/12/2026,
        audit point E1 (computed while drawing before).
    """
    spin: str
    weight: float
    hole: Any
    electron: Any
    isovalues: Optional[Tuple[Isovalue, Isovalue]] = None


@dataclass
class NTOState:
    """NTO of one excited state (data_enrichment.excited_states; a dict until 08/12/2026).

    Attributes
    ----------
    state : int
        Number of the state in the log (1-based).
    pairs : list of NTOPair
        By decreasing weight.
    x_norm : float
        Completeness of the printed amplitudes, nto.amplitude_norm: sum X^2 - sum Y^2 (sum X^2 until
        10/12/2026); compared with nto.X_NORM_COMPLETE_THRESHOLD.
    n_amplitudes : int
        Number of printed excitation amplitudes.
    complete : bool
        x_norm at least nto.X_NORM_COMPLETE_THRESHOLD.
    """
    state: int
    pairs: List[NTOPair]
    x_norm: float
    n_amplitudes: int
    complete: bool


@dataclass
class CDFTIndices:
    """Conceptual DFT indices of the reference (data_enrichment.conceptual_dft.CDFT_indices; a tuple of
    12 values until 08/12/2026, audit point E2). None for what cannot be computed.

    Attributes
    ----------
    A, I, chi, eta, omega : float or None
        Electron affinity, ionization potential, electronegativity, hardness (I - A) and
        electrophilicity, in eV.
    delta_n : float or None
        Electron flow chi / eta (a number of electrons).
    fplus_mulliken, fminus_mulliken, dual_mulliken : numpy.ndarray or None
        Condensed f+, f- and dual descriptor per atom, from the Mulliken charges.
    fplus_hirshfeld, fminus_hirshfeld, dual_hirshfeld : numpy.ndarray or None
        The same from the Hirshfeld charges (empty when a log has none).
    """
    A: Optional[float] = None
    I: Optional[float] = None
    chi: Optional[float] = None
    eta: Optional[float] = None
    omega: Optional[float] = None
    delta_n: Optional[float] = None
    fplus_mulliken: Optional[Any] = None
    fminus_mulliken: Optional[Any] = None
    dual_mulliken: Optional[Any] = None
    fplus_hirshfeld: Optional[Any] = None
    fminus_hirshfeld: Optional[Any] = None
    dual_hirshfeld: Optional[Any] = None


@dataclass
class ExcitedStateDensities:
    """Density difference, charge-transfer indices and transition density of one excited state
    (data_enrichment.transition_densities.ES_densities; a positional tuple until 08/12/2026, audit
    point E2). Grids on the meshgrid returned with them (bohr).

    Attributes
    ----------
    edd : numpy.ndarray
        Unrelaxed density difference, excited minus ground state (e/bohr^3).
    lambda_index : float or None
        Lambda index of Peach et al. (0 to 1).
    d_ct_pm, q_ct, mu_ct_debye : float
        Charge-transfer distance (pm), charge (e) and dipole (Debye) of Le Bahers et al.
    electron_barycentre : numpy.ndarray
        Barycentre of the density increase (Delta rho > 0, R+ of Le Bahers et al.): where the excited
        electron goes, the region that becomes more negative (bohr).
    hole_barycentre : numpy.ndarray
        Barycentre of the density decrease (Delta rho < 0, R- of Le Bahers et al.): the hole, the region
        that becomes more positive (bohr). Named electron / hole rather than plus / minus, which reads as
        a charge (Thomas Cauchy, 08/12/2026).
    transition_density : numpy.ndarray or None
        Transition density rho_T (None without signed amplitudes: ORCA without TDA); turned in place
        into the charge transition density by chiroptics.transition_dipole.
    transition_dipole : numpy.ndarray or None
        First moment of -rho_T on the grid (e.bohr).
    centre : numpy.ndarray or None
        Mean position weighted by |rho_T| (bohr); the centroid of the atoms when rho_T is zero
        (transition_densities.density_centre, since 10/12/2026).
    edd_isovalue, transition_density_isovalue : Isovalue or None
        Iso-values of the pictures of edd and of the charge transition density
        (data_enrichment.isovalues.picture_isovalues; computed while drawing until 09/12/2026,
        audit point E1). The emission picture draws -edd, whose iso-value is the same.
    """
    edd: Any
    lambda_index: Optional[float]
    d_ct_pm: float
    q_ct: float
    mu_ct_debye: float
    electron_barycentre: Any
    hole_barycentre: Any
    transition_density: Optional[Any] = None
    transition_dipole: Optional[Any] = None
    centre: Optional[Any] = None
    edd_isovalue: Optional[Isovalue] = None
    transition_density_isovalue: Optional[Isovalue] = None


@dataclass
class ExcitedStatesDerivedData:
    """Derived data of the vertical excited states, per model: selected states, charge-transfer
    indices (Tozer lambda, d_ct, q_ct), density difference grids, transition dipoles,
    absorption and CD spectra, NTO pairs.
    """
    nto_pairs: List[Optional[List[NTOState]]]
    # per model: the model whose basis set, orbitals and atoms the NTO pairs of that TD are drawn with (the TD itself,
    # excited_states._td_orbitals); one value for every TD until 22/12/2026, the last TD's, whose basis set could differ
    # from that of the coefficients of the pairs of an earlier TD (Codex review of 0153917..11df907, finding N4)
    nto_references: List[Optional[Any]]
    # selected states (selection.mode relevant): {state index (0-based): [reasons, in words]}, and the
    # indices of the states that the cap (max_selected_states) left out (state_selection; typed on
    # 08/12/2026, audit point E2)
    selection_reasons: List[Optional[Dict[int, List[str]]]]
    selection_dropped: List[Optional[List[int]]]
    # indices (0-based) of the selected states, every selection.mode (compute.select_excited_states_
    # indices); the transition table of full and si reports shows these states. Stored since
    # 04/12/2026: before, the table showed the states that had a Lambda index, which only the
    # selected states with amplitudes and MO coefficients get (review finding 1.3)
    selected_indices: List[Optional[List[int]]]
    # per state: Lambda (no unit, 0 to 1), d_CT (pm), q_CT (e); ES_densities: output of
    # transition_densities.ES_densities (densities in e/bohr^3, see there); grid axes, bohr
    Tozer_lambda: List[Optional[List[float]]]
    d_ct: List[Optional[List[float]]]
    q_ct: List[Optional[List[float]]]
    ES_densities: List[Optional[List[Optional[ExcitedStateDensities]]]]
    grid_X: List[Optional[Any]]
    grid_Y: List[Optional[Any]]
    grid_Z: List[Optional[Any]]
    # transition density and dipole of each selected state (chiroptics.transition_dipole); for
    # a chiral molecule, "dissymmetry_length" and "dissymmetry_velocity" are the factors g = 4 R / D of the state
    # in the two gauges (excited_states.add_dissymmetry)
    transition_dipoles: List[Optional[List[Any]]]
    # rotatory strengths in the velocity gauge (10^-40 cgs) of every log that has the velocity
    # and magnetic transition dipoles, vertical and optimized excited states alike
    # (data_enrichment.excited_states.compute_velocity_rotatory_strengths); None without them
    rotatory_strengths_velocity: List[Optional[List[Any]]]
    # rotatory strengths (10^-40 cgs) of the CD and CPL spectra, of their sticks and of the selection of the states
    # by their CD band, and their gauge, "velocity" or "length" (chiroptics.spectrum_rotatory_strengths; audit
    # finding F-SCI-3, 15/12/2026: R(length) until then)
    spectrum_rotatory_strengths: List[Optional[List[Any]]]
    spectrum_gauge: List[Optional[str]]
    # rotatory strengths of the other gauge (chiroptics.other_gauge_rotatory_strengths), None when the log does
    # not give them for every state: the dashed curve and the last column of the spectrum text files (F-SCI-3)
    other_gauge_rotatory_strengths: List[Optional[List[Any]]]
    # chirality of each log with rotatory strengths, from its geometry (chiroptics.compute_chirality,
    # audit point A3, 06/12/2026): RMSD (A) to its mirror image once superimposed (inf: chiral, no
    # bond-keeping numbering), and whether the CD / CPL spectra, magnetic transition dipoles and
    # dissymmetry factors are given (chiral geometry and one |R| above CHIRAL_ROTATORY_STRENGTH)
    mirror_distance: List[Optional[float]]
    chiroptical: List[Optional[bool]]
    # spectra on the wavenumbers xvalues (cm-1): absorption as the molar absorption coefficient
    # epsilon, CD as Delta epsilon, both L mol-1 cm-1 (data_enrichment.spectra)
    absorption_spectrum: List[Optional[Any]]
    CD_spectrum: List[Optional[Any]]
    # CD from the other gauge (other_gauge_rotatory_strengths), and how much the two curves contradict each
    # other (chiroptics.gauge_disagreement: fraction, and wavenumber of the worst contradicted band, cm-1);
    # None without the other gauge. Flagged from parameters.GAUGE_DISAGREEMENT_THRESHOLD (F-SCI-3, 15/12/2026)
    CD_spectrum_other_gauge: List[Optional[Any]]
    gauge_disagreement: List[Optional[float]]
    gauge_disagreement_cm: List[Optional[float]]
    # chiroptics.gauges_disagree(gauge_disagreement): the dashed curve, the caption sentence and the JSON flag
    CD_gauges_disagree: List[Optional[bool]]
    xvalues: List[Optional[Any]]
    # largest |R| (10^-40 cgs) of each log with rotatory strengths (chiroptics.compute_chirality),
    # quoted when a CD / CPL spectrum is not drawn; computed by the report until 10/12/2026 (audit
    # point E1)
    largest_rotatory_strength: List[Optional[float]] = None
    # per log, per state: sum X^2 - sum Y^2 of the finite printed excitations and de-excitations
    # (nto.amplitude_norm; sum X^2 until 10/12/2026; None for a state without amplitudes), the completeness of the amplitudes (nto.X_NORM_COMPLETE_THRESHOLD)
    # (excited_states.compute_amplitude_norms); computed by the report and by section_status until
    # 10/12/2026 (audit point E1)
    amplitude_norms: List[Optional[List[Optional[float]]]] = None


@dataclass
class PhosphorescenceSublevel:
    """One spin-orbit coupled sublevel of the emitting triplet (data_enrichment.optimized_excited_states.
    compute_phosphorescence; a dict until 08/12/2026, audit point E2).

    Attributes
    ----------
    energy : float
        Vertical emission energy (cm-1).
    fosc : float
        Oscillator strength towards the ground state.
    k_r : float
        Radiative rate (s-1, Strickler-Berg, refractive index 1: units.RADIATIVE_RATE_PER_F_CM1_SQUARED).
    """
    energy: float
    fosc: float
    k_r: float


@dataclass
class Phosphorescence:
    """Phosphorescence of an optimized triplet (a dict until 08/12/2026).

    Attributes
    ----------
    state : str
        Label of the triplet (T1...).
    sublevels : list of PhosphorescenceSublevel
    k_r : float
        Mean radiative rate of the sublevels in thermal equilibrium (s-1).
    lifetime : float or None
        1 / k_r (s); None when k_r is 0.
    xvalues, spectrum : numpy.ndarray
        Phosphorescence spectrum (cm-1; molar coefficient of stimulated emission of the triplet, L mol-1 cm-1: mean of the
        sublevels).
    """
    state: str
    sublevels: List[PhosphorescenceSublevel]
    k_r: float
    lifetime: Optional[float]
    xvalues: Any
    spectrum: Any


@dataclass
class RelaxedState:
    """Energies (eV) of an optimized excited state (data_enrichment.relaxed_states: definitions and conditions; audit
    finding F-SCI-6, 17/12/2026).

    Attributes
    ----------
    state : str
        Label (S1, T1...).
    log_file : str
        Log file of the optimization (or of the frequencies, when it is the only one).
    method, solvent : str or None
        Method of the excited states (TD-DFT, TDA) and medium.
    solvent_model : str or None
        "linear response", "cLR" (corrected linear response) or "external iteration" in an implicit solvent, None in the gas
        phase.
    emission_log_file, emission_regime, absorption_log_file, absorption_regime : str or None
        Logs of the two vertical energies, and their solvent: "equilibrium" or "non-equilibrium" with the state (None in the gas
        phase, or not printed).
    vertical_emission, adiabatic, zero_zero, vertical_absorption : float or None
        None: not given, with the reason in ``reasons``.
    zero_zero_scale_factors : tuple or None
        Frequency scale factors of the zero-point energies of the 0-0 energy, ground state then excited state, as the
        programs applied them (1.0: not scaled; None in the tuple: not printed by the program); None without 0-0 energy.
    stokes_shift : float or None
        Excited singlets of a closed-shell molecule only.
    k_r, lifetime : float or None
        Fluorescence rate (s-1) and radiative lifetime 1 / k_r (s), refractive index 1; same states as the Stokes shift.
    ground_state_log_file, ground_state_zpe_log_file : str or None
        Logs of the ground-state energy (zero of the adiabatic energy) and of its zero-point energy (0-0 energy), chosen per
        role (data_enrichment.reference_roles, 20/12/2026); None when the value is not given.
    reasons : dict
        {name of a missing value: why, in words}.
    """
    state: str
    log_file: str
    method: Optional[str]
    solvent: Optional[str]
    vertical_emission: Optional[float] = None
    adiabatic: Optional[float] = None
    zero_zero: Optional[float] = None
    zero_zero_scale_factors: Optional[Tuple[Optional[float], Optional[float]]] = None
    vertical_absorption: Optional[float] = None
    absorption_log_file: Optional[str] = None
    solvent_model: Optional[str] = None
    emission_log_file: Optional[str] = None
    emission_regime: Optional[str] = None
    absorption_regime: Optional[str] = None
    stokes_shift: Optional[float] = None
    k_r: Optional[float] = None
    lifetime: Optional[float] = None
    ground_state_log_file: Optional[str] = None
    ground_state_zpe_log_file: Optional[str] = None
    reasons: Dict[str, str] = field(default_factory=dict)


@dataclass
class OptimizedExcitedStatesDerivedData:
    """Derived data of the optimized excited states, per model: charge-transfer indices, density
    difference grids, emission and CPL spectra, and the model whose orbitals gave the
    density differences (``orbitals_log_idx``).
    """
    # per state: Lambda (no unit, 0 to 1), d_CT (pm), q_CT (e); ES_densities: output of
    # transition_densities.ES_densities (densities in e/bohr^3, see there); grid axes, bohr
    Tozer_lambda: List[Optional[List[float]]]
    d_ct: List[Optional[List[float]]]
    q_ct: List[Optional[List[float]]]
    ES_densities: List[Optional[List[Optional[ExcitedStateDensities]]]]
    grid_X: List[Optional[Any]]
    grid_Y: List[Optional[Any]]
    grid_Z: List[Optional[Any]]
    # transition density and dipole of the emitting state (chiroptics.transition_dipole), with
    # "dissymmetry_length" and "dissymmetry_velocity" (g) for a chiral molecule
    transition_dipoles: List[Optional[List[Any]]]
    # spectra on the wavenumbers xvalues (cm-1), with the band shapes of the absorption: emission
    # as epsilon of the emitting transition, CPL as Delta epsilon, L mol-1 cm-1
    emission_spectrum: List[Optional[Any]]
    CPL_spectrum: List[Optional[Any]]
    # CPL from the other gauge, the R of the emitting state in the gauge of the CPL and in the other one
    # (10^-40 cgs, for the caption) and the disagreement of the two curves (1 when these two R have opposite
    # signs, else 0; chiroptics.gauge_disagreement); None without the other gauge (F-SCI-3, 15/12/2026)
    CPL_spectrum_other_gauge: List[Optional[Any]]
    CPL_rotatory_strengths: List[Optional[List[float]]]
    CPL_gauge_disagreement: List[Optional[float]]
    CPL_gauges_disagree: List[Optional[bool]]
    xvalues: List[Optional[Any]]
    # index of the log whose orbitals and geometry gave the emission EDD (the opt_es log
    # itself when it has MO coefficients, else the ground-state reference)
    orbitals_log_idx: List[Optional[int]]
    # Phosphorescence of an optimized triplet with SOC
    # (data_enrichment.optimized_excited_states.compute_phosphorescence): sublevels (energy cm-1,
    # fosc, k_r s-1), mean k_r, radiative lifetime, spectrum
    phosphorescence: List[Optional[Phosphorescence]]
    # Adiabatic, 0-0 and vertical energies of each optimized state (one entry per state, not per log), and the
    # adiabatic S1 - T1 energy (eV; None unless both are optimized) (data_enrichment.relaxed_states; F-SCI-6, 17/12/2026)
    relaxed_states: Optional[List[RelaxedState]] = None
    s1_t1_gap: Optional[float] = None

@dataclass
class SectionStatus:
    """Status of one section of the report (data_enrichment.section_status; audit point B3, the
    maintainer's decision of 08/12/2026: one status per section, with its reason).

    Attributes
    ----------
    section : str
        Key of the section (section_status.SECTIONS).
    status : str
        "computed", "approximate", "unavailable", "not requested" or "failed".
    reason : str or None
        Why, in words (None for computed and not requested).
    log_file : str or None
        The log file it concerns, when it concerns one.
    """
    section: str
    status: str
    reason: Optional[str] = None
    log_file: Optional[str] = None


@dataclass
class ThermochemistryDerivedData:
    """Conventions of the thermochemistry of each model (data_enrichment.thermochemistry, audit
    finding F-SCI-5, 18/12/2026).

    Attributes
    ----------
    vibrational_entropy_model : list of str or None
        "harmonic" (Gaussian, which does not name its model: the rigid rotor and harmonic
        oscillator) or "QRRHO" (ORCA's quasi-RRHO of Grimme for the entropy); None when not known.
    solution_standard_state_correction : list of float or None
        Hartree. For a log in an implicit solvent: what changes the free energy of the ideal gas at
        the pressure of the log into that of a solution at 1 mol/L, RT ln(c R T / P); not added to
        any value of the report. None in the gas phase or without temperature and pressure.
    geometry_symmetry_number : list of int or None
        Rotational symmetry number of the last geometry of the log, found with a tolerance of
        parameters.SYMMETRY_TOLERANCE (data_enrichment.thermochemistry.geometry_symmetry_number).
    symmetry_free_energy_shift : list of float or None
        Hartree. When the geometry has a larger symmetry number than the one the program used:
        k T ln(sigma_geometry / sigma_program), what G would gain with the symmetry number of the geometry
        (the entropy of the log is too large by k ln of that ratio); not applied. None otherwise.
    low_frequencies : list of list of float or None
        Real frequencies (cm-1) below parameters.LOW_FREQUENCY_THRESHOLD.
    """
    vibrational_entropy_model: List[Optional[str]]
    solution_standard_state_correction: List[Optional[float]]
    geometry_symmetry_number: List[Optional[int]]
    symmetry_free_energy_shift: List[Optional[float]]
    low_frequencies: List[Optional[List[float]]]
    # Frequency scale factors given by the user (output.include.frequencies; not checked: shown as the user's),
    # and the values recomputed with them (data_enrichment.thermochemistry.scaled_thermochemistry): hartree
    # (entropy hartree/K as cclib), None when not recomputed (no factor, or the reason in *_not_applied); IR
    # wavenumbers in cm-1, in the order of the log.
    thermochemistry_scale_factor: Optional[float] = None
    IR_scale_factor: Optional[float] = None
    scaled_zero_point_energy: List[Optional[float]] = None
    scaled_electronic_thermal_energy: List[Optional[float]] = None
    scaled_enthalpy: List[Optional[float]] = None
    scaled_entropy: List[Optional[float]] = None
    scaled_free_energy: List[Optional[float]] = None
    scaled_frequencies: List[Optional[List[float]]] = None
    # why the factor of the user is not applied to a log (the program scaled it already, or does not say), or why
    # its entropy and free energy are not recomputed; None when applied
    scale_factor_not_applied: List[Optional[str]] = None
    entropy_not_scaled: List[Optional[str]] = None
    IR_scale_factor_not_applied: List[Optional[str]] = None


@dataclass
class DerivedData:
    """Everything computed for the report from the parsed data."""
    molecule: MoleculeDerivedData
    wavefunction: WavefunctionDerivedData
    reactivity: ReactivityDerivedData
    excited_states: ExcitedStatesDerivedData
    optimized_excited_states: OptimizedExcitedStatesDerivedData
    thermochemistry: ThermochemistryDerivedData
    # status of each section of the report (data_enrichment.section_status, audit point B3)
    section_status: Optional[List[SectionStatus]] = None


@dataclass
class ComputedData:
    """Data of the report: metadata, molecule, details, results of each model, derived data."""
    metadata: Metadata
    molecule: Molecule
    comp_details: ComputationDetails
    results: Results
    derived: DerivedData


def initialize_field(field_type, n):
    """Empty value of a field: ``[None] * n`` for a list field, None otherwise.

    Parameters
    ----------
    field_type : type
        Annotation of the dataclass field.
    n : int
        Number of models.
    """
    origin = get_origin(field_type)
    args = get_args(field_type)

    # Handle list of values for each logfile
    # List[T]
    if origin is list and args:
        return [None for _ in range(n)]

    # Handle unique values
    # Optional[T] (Union[T, None])
    if origin is Union and type(None) in args:
        return None

    # Default case : return None
    return None


def init_dataclass(cls, n):
    """Build an empty dataclass for n models, recursively (nested dataclasses are built too).

    ``Metadata.log_files`` starts as ``["N/A"] * n`` and ``Metadata.ref_log_file_idx`` as 0.

    Parameters
    ----------
    cls : dataclass type
    n : int

    Raises
    ------
    ValueError
        cls is not a dataclass.
    """
    if not is_dataclass(cls):
        raise ValueError(f"{cls} is not a dataclass")

    init_kwargs = {}
    for field in fields(cls):
        field_type = field.type

        # Special Case : Init metadata.log_files to "N/A"
        if cls.__name__ == "Metadata" and field.name == "log_files":
            init_kwargs[field.name] = ["N/A"] * n
            continue
        
        # Special Case : Init Metadata.ref_log_file_idx to 0
        if cls.__name__ == "Metadata" and field.name == "ref_log_file_idx":
            init_kwargs[field.name] = 0
            continue

        if inspect.isclass(field_type) and is_dataclass(field_type):
            init_kwargs[field.name] = init_dataclass(field_type, n)
        else:
            init_kwargs[field.name] = initialize_field(field_type, n)

    return cls(**init_kwargs)


def init_computed_data(n):
    """Empty ComputedData for n models.

    Parameters
    ----------
    n : int
        Number of parsed models (at least 1).

    Returns
    -------
    ComputedData
    """
    if (n < 1):
        raise ValueError(f"The value n (number of log files) to initialize ComputedData must be at least 1 and not {n}.")
    
    return init_dataclass(ComputedData, n)


def reference_first(n, ref_id):
    """Indexes 0..n-1 of the models, the reference first (the original order when ref_id is not
    one of them).

    Why the reference first: it is the main calculation (ground-state optimization, whose
    geometry and wavefunction the report is built on), and it is not always the first log of the
    YAML file (reference: true can be set on any entry). It orders the rows and tables written
    per model (computational details, thermochemistry, IR); in data_enrichment.molecule.geometry_groups it also
    makes the coordinates printed for the group of the reference its own, the other models of
    the group being compared to them within SAME_GEOMETRY_TOL. Written once on 04/12/2026 (step
    10 of the review; four copies before). The table of the log files follows JOB_SEQUENCE.
    Here, in the lowest layer, since 10/12/2026 (audit point E1): the report and data_enrichment
    (geometry groups) both use it.
    """
    if ref_id is None or not 0 <= ref_id < n:
        return list(range(n))
    return [ref_id] + [i for i in range(n) if i != ref_id]


def config_logfile(config, computed_data, log_idx):
    """YAML entry (Config.logfiles item) of a model.

    Models and YAML entries differ when a log file has several steps.

    Parameters
    ----------
    config : Config
    computed_data : ComputedData
    log_idx : int
        Index of the model.

    Returns
    -------
    LogFile
    """
    idx = computed_data.metadata.config_indexes[log_idx]
    return config.logfiles[log_idx if idx is None else idx]
