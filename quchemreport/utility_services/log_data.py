"""LogData: the data read from one calculation step (pydantic model).

scanlog.logfile_to_obj fills one LogData per step of a log file, from cclib and RDKit.
The model has four sections: ``metadata`` (file, parser), ``molecule`` (composition, charge,
connectivity, starting geometry), ``comp_details`` (program, method, basis set, options) and
``results`` (wavefunction, geometry, frequencies, excited states). Every field defaults to None:
a value missing in a log stays None.

Units: given beside each field. They are those of cclib, except the total, starting and
thermochemical energies, converted to hartree by scanlog; the MO energies stay in eV and the
excitation energies in cm-1, as cclib gives them. Checked on 07/12/2026 (audit point E4) on the
H2CO and HCFClBr test logs of Gaussian 09 and ORCA 6.1, each value against the line of the log
that prints it (studies/2026-12-06-audits/point_E4/units/measure.py and measure.txt). Where the value
contradicts cclib's documentation (cclib/parser/data.py), the comment gives the unit of the
value and says so. Until then this docstring said "hartree for the energies", which was wrong
for the MO and excitation energies, and utility_services/JSON_units.txt (read by no code, removed the same day) gave
about ten units.
Assignments are validated (``validate_assignment``), so a value of the wrong type is refused.
"""

import re
from typing import Any, Dict, List, Optional, Tuple, Union

from pydantic import BaseModel

# cclib models (metadata dispersion; pfd: Petersson-Frisch, built into APFD, read by cclib with the
# change of 06/12/2026); "unidentified": a dispersion energy without a model that cclib names (scanlog).
DISPERSION_LABELS = {"d2": "D2", "d3zero": "D3(0)", "d3bj": "D3(BJ)", "d4": "D4", "vv10": "VV10",
                     "pfd": "PFD", "unidentified": "dispersion (model not identified)"}


def functional_label(functional, dispersion=None):
    """Functional with its dispersion correction, e.g. ``"B3LYP + D3(BJ)"``.

    This is the level of theory compared between log files (conformity.check_theory) and
    shown in the report. Built-in corrections are shown too (``"wB97XD + D2"``), since cclib
    reads the model from what the program prints.

    Parameters
    ----------
    functional : str
    dispersion : str, optional
        cclib dispersion model (d2, d3zero, d3bj, d4, vv10, pfd), or "unidentified", see
        DISPERSION_LABELS.

    Returns
    -------
    str
    """
    if dispersion is None:
        return functional
    return f"{functional} + {DISPERSION_LABELS.get(dispersion, dispersion)}"


# Methods of cclib (metadata["methods"]) that do not name the level of theory by themselves: "DFT" without the
# functional, and the placeholder of scanlog when cclib gives no method.
UNNAMED_METHODS = (None, "N/A", "DFT")


def level_of_theory(general) -> Optional[str]:
    """Level of theory of a log, compared between the log files (conformity.check_theory): the functional with
    its dispersion correction (functional_label) when the log has one, otherwise the method that cclib reads
    last (HF, MP2, CCSD-T for Gaussian, CCSD(T) for ORCA: the target method; Gaussian lists the by-products
    MP3, MP4 before it), with the dispersion correction if any; None when neither is read.

    Why (Thomas Cauchy, 14/12/2026; audit F-SCI-2, docs/decisions/2026-12-14-level-of-theory.md): until
    then every log without a functional had the same label, so that an MP2 and a CCSD(T) log, or HF and MP2,
    passed the check, and the ionization potential or electron affinity could mix two methods. A log whose
    level of theory is not read (None: no functional and no method, or "DFT" without its functional) cannot be
    checked against the others (scanlog.process_logfile: a report from it alone; left out among other files;
    a stop when it is the reference among other files).

    Parameters
    ----------
    general : CompDetailsGeneral
    """
    if general.functional is not None:
        return functional_label(general.functional, general.dispersion)
    if general.last_theory not in UNNAMED_METHODS:
        return functional_label(general.last_theory, general.dispersion)
    return None


def program_version_label(package, version):
    """Program and version as chemists write them: 'Gaussian 09, revision D.01' (cclib
    package_version '2009+D.01'), 'ORCA 6.1.0' ('6.1.0.post0'); None without a program nor a version.

    Shared by the report (report_generator.computational_details.program_label, which adds
    '(not tested with QuChemReport)' for a program outside config.TESTED_PROGRAMS) and the
    conformity check of the program versions, which compares these labels so that '6.1.0.post0'
    and '6.1.0' are one version. Moved out of computational_details on 12/12/2026: the
    quality_check_engine layer must not import report_generator (tests/test_layers.py), and
    TESTED_PROGRAMS lives in config, above this layer, hence the split."""
    names = {"gaussian": "Gaussian", "orca": "ORCA", "gamess": "GAMESS"}
    name = names.get(str(package).lower(), str(package)) if package else ""
    if version is None:
        return name or None
    v = str(version)
    if name == "Gaussian":
        m = re.match(r"(\d{4})\+(\S+)", v)
        if m:
            return f"Gaussian {m.group(1)[2:]}, revision {m.group(2)}"
    if name == "ORCA":
        v = v.split(".post")[0]
    return f"{name} {v}".strip()


class CustomModel(BaseModel):
    """Base of the models: assignments are validated against the field types."""
    model_config = {
        "validate_assignment": True,
    }

class Metadata(CustomModel):
    """Origin of the model: parser version, step file name, whether it has MO coefficients
    (``discretizable``), and index of its entry in the YAML file (``config_idx``).
    """
    parser_version: str = None
    log_file: str = None
    discretizable: bool = None
    archivable: bool = None
    archivable_for_new_entry: bool = None
    # Index of the YAML logfiles entry this model comes from (a log file may contain several steps)
    config_idx: int = None
    # What the step is, read through cclib (scanlog.kinds_read: "opt", "freq", "td"), to check the types of the YAML
    # file step by step (scanlog.step_types; Thomas Cauchy, 20/12/2026)
    kinds_read: List[str] = None


class MoleculeConnectivity(CustomModel):
    """Bonds of the last geometry (utility_services.molecule_graph): atom index pairs, both
    directions. No bond orders: nothing used them (removed on 28/11/2026)."""
    atom_pairs: List[Tuple[int, int]] = None


class Molecule(CustomModel):
    """Composition of the molecule: formula, atoms, charge, multiplicity, bonds and the
    starting geometry and energy of the calculation.
    """
    # chirality, atoms_valence and the canonical SMILES 'can' (Open Babel) were removed on
    # 28/11/2026: nothing used them; whether a CD spectrum is drawn depends on the rotatory
    # strengths, not on a perceived chirality. InChI, SMILES and monoisotopic mass moved the
    # same day to ComputedData (data_enrichment.compute, once for the reference log).
    connectivity: MoleculeConnectivity = MoleculeConnectivity()
    formula: str = None
    nb_atoms: int = None
    nb_heavy_atoms: int = None
    charge: int = None
    multiplicity: int = None
    # atomic numbers
    atoms_Z: List[int] = None
    # masses of the atoms used by the program (u, cclib atommasses): average atomic masses for ORCA (C 12.011),
    # isotope masses for Gaussian (C 12.0); for the moments of inertia of the quasi-RRHO entropy of ORCA (F-SCI-5)
    atoms_masses: List[float] = None
    # nuclear_spins: List[float] = None # TODO: TO CHECK (Value unused / Maybe later)
    # atoms_Zeff: List[float] = None # TODO: TO CHECK (Value unused / Maybe later)
    # nuclear_QMom: List[float] = None # TODO: TO CHECK (Value unused / Maybe later)
    # nuclear_gfactors: List[float] = None # TODO: TO CHECK (Value unused / Maybe later)
    # Angstrom, first geometry of the step (cclib atomcoords[0])
    starting_geometry: List[List[float]] = None
    # hartree, first SCF energy of the step (cclib scfenergies in eV, converted by scanlog)
    starting_energy: float = None
    # hartree, computed from the first geometry (scanlog.nuclear_repulsion_energy)
    starting_nuclear_repulsion: float = None

class CompDetailsGeneral(CustomModel):
    """Computational details: program and version, methods, functional and dispersion model,
    basis set (name, pickled cclib gbasis and its MD5 hash, size, AO names), closed or open
    shell, solvent, SCF targets, core electrons per atom (ECP), and the job types given in
    the YAML file.
    """
    package: str = None
    package_version: str = None
    all_unique_theory: List[str] = None
    last_theory: str = None
    list_theory: List[str] = None
    # None for a method without a functional (HF, MP2, coupled cluster). Declared Optional since 14/12/2026
    # (audit F-ENG-1): with validate_assignment, scanlog.logfile_to_obj stopped every ORCA log without DFT
    # (HF, MP2, RI-MP2, CCSD(T), ORCA 6.1 and 7.0) with a ValidationError when it set the functional that
    # _orca_functional reads in the log (None without a DFT block); the user read "Reading ... failed in cclib".
    functional: Optional[str] = None
    # Dispersion model from cclib (metadata["dispersion"]): d2, d3zero, d3bj, d4 or vv10
    dispersion: str = None
    basis_set_name: str = None
    basis_set: str = None
    basis_set_md5: str = None
    basis_set_size: int = None
    ao_names: List[str] = None
    is_closed_shell: bool = None
    # DFT integration grid as the report writes it (scanlog.integration_grid_label); None without DFT or when not read
    integration_grid: Optional[str] = None
    # Resolution-of-the-identity (density fitting) approximations by term, as cclib gives them: J (Coulomb),
    # K (exchange), C (correlation), e.g. {"J": "RI", "K": "COSX"} for RIJCOSX; None without any
    ri: Optional[Dict[str, str]] = None
    auxiliary_basis_sets: Optional[List[str]] = None
    solvent: str = None
    scf_solvation: Optional[str] = None            # "non-equilibrium": SCF in the solvent frozen by another state (sp_es)
    solvent_reaction_field: Optional[str] = None   # implicit solvent model (None: gas phase; "unknown": asked in the input, not read)
    # SCF convergence criteria of the program, in its order (cclib scftargets): energy changes in
    # hartree, density changes and DIIS errors in atomic units (Gaussian: RMS density, max density,
    # energy; ORCA: energy first)
    scf_targets: List[List[float]] = None
    # electrons replaced by an ECP, per atom
    core_electrons_per_atoms: List[int] = None
    job_type: List[str] = None

class CompDetailsGeometry(CustomModel):
    """Convergence targets of the geometry optimization."""
    # geometry convergence criteria of the program, in its order (cclib geotargets): forces or
    # gradients in hartree/bohr, displacements in bohr, ORCA's energy change in hartree (Gaussian:
    # max force, RMS force, max displacement, RMS displacement; ORCA: energy, max gradient, RMS
    # gradient, max step, RMS step)
    geometric_targets: List[float] = None


class CompDetailsFreq(CustomModel):
    """Temperature and anharmonicity options of the frequency calculation."""
    # kelvin
    temperature: Union[float, List[float]] = None # TODO : TO CHECK (DATA NOT FOUND IN SCANLOG & NOT SURE FOR TYPE)
    # cm-1 (cclib vibanharms)
    anharmonicity: List[List[float]] = None # TODO : TO CHECK (NOT SURE FOR TYPE)
    # Conventions of the thermochemistry, as the program states them (audit finding F-SCI-5, 18/12/2026):
    # atm (cclib pressure)
    pressure: Optional[float] = None
    # symmetry number of the rotational entropy (cclib metadata rotational_symmetry_number) and the point
    # group it comes from (Gaussian: the full point group, metadata symmetry_detected; ORCA: the point group
    # of its thermochemistry, metadata thermochemistry_point_group), lower case as cclib gives it
    rotational_symmetry_number: Optional[int] = None
    point_group: Optional[str] = None
    # model of the vibrational entropy when the program names it: "QRRHO" (ORCA 5 and later, Grimme's
    # quasi-RRHO) and its reference frequency in cm-1 (ORCA 6 and later); None when not named (Gaussian)
    vibrational_entropy_model: Optional[str] = None
    vibrational_entropy_reference_frequency: Optional[float] = None
    # frequency scale factors applied by the program (F-SCI-5, 19/12/2026; cclib metadata of the same names): for the
    # thermochemistry, and already in the printed frequencies (vibrational_freq). Gaussian Freq=ReadIsotopes scales the
    # thermochemistry only; ORCA ScalFreq both. 1.0 when not scaled, None when the program does not print it.
    thermochemistry_frequency_scale_factor: Optional[float] = None
    vibfreqs_scale_factor: Optional[float] = None


# Types of the calculations at the optimized geometry of an excited state: their geometry is not that of the reference
EXCITED_GEOMETRY_TYPES = {"opt_es", "freq_es", "td_es", "sp_es"}
# comp_details.general.solvent of a calculation without implicit solvent (scanlog.solvent_description)
GAS_PHASE = "none (gas phase)"


class CompDetailsExcitedStates(CustomModel):
    """Number of computed excited states."""
    # number of excited states computed
    nb_et_states: int = None
    # printing cutoff of the excitation amplitudes, read from the input echo
    # (scanlog.amplitude_print_cutoff): {"quantity": "abs" | "weight", "value", "source"}
    amplitude_print_cutoff: Dict[str, Any] = None
    # linear-response method of the excited states as cclib reads it (metadata excited_states_method):
    # "TD-DFT" or "RPA" (full linear response), "TDA" or "CIS" (Tamm-Dancoff), or another name (EOM-CCSD...);
    # it chooses the gauge of the CD and CPL spectra (chiroptics.spectrum_rotatory_strengths)
    method: str = None
    # implicit solvent of the excitation energies, as printed (cclib metadata excited_states_solvation): "equilibrium"
    # (default of the excited state optimizations of Gaussian and ORCA) or "non-equilibrium" (default of their single
    # points); None in the gas phase or when the log does not print it (data_enrichment.relaxed_states; F-SCI-6)
    solvation: str = None
    # energy of one state with the solvent polarized by its own density (cclib metadata state_specific_solvation, Gaussian):
    # {"method": "cLR" (corrected linear response) or "external iteration", "regime", "total_energy" (hartree), "state"
    # (0-based)}; None otherwise
    state_specific: Dict[str, Any] = None
    # et_sym_constraints: str = None # TODO: Maybe Later


class CompDetails(CustomModel):
    """``comp_details`` section: general, geometry, frequency and excited state details."""
    general: CompDetailsGeneral = CompDetailsGeneral()
    geometry: CompDetailsGeometry = CompDetailsGeometry()
    freq: CompDetailsFreq = CompDetailsFreq()
    excited_states: CompDetailsExcitedStates = CompDetailsExcitedStates()


class ResultsWaveFunction(CustomModel):
    """Wavefunction results: HOMO indexes, MO energies, symmetries and coefficients (kept up to
    a cutoff, see scanlog.wavefunction_results_subsection), total energy, atomic charges,
    multipole moments and SCF values. The conceptual DFT fields (A, I, Chi, Eta, Omega,
    DeltaN, condensed Fukui functions) are not filled by the parser.
    """
    homo_indexes: List[int] = None
    # eV (cclib moenergies), one list per spin; NOT hartree: HOMO of H2CO -7.574 eV = -0.27835
    # hartree printed by Gaussian
    MO_energies: List[List[float]] = None
    MO_sym: List[List[str]] = None
    MO_number: int = None
    MO_number_kept: int = None
    # coefficients of the MO on the basis functions (no unit), kept up to a cutoff
    MO_coefs: List[List[List[float]]] = None
    # hartree (cclib gives eV, converted by scanlog._hartree)
    total_molecular_energy: float = None
    # method of total_molecular_energy: SCF, MP2..MP5, double hybrid, CCSD, CCSD(T) (scanlog._total_energy)
    total_energy_method: str = None
    # no unit, <S^2> of the last SCF, without spin projection (cclib spinexpect); None for a closed shell
    scf_s2: float = None
    # e, per atom
    Mulliken_partial_charges: List[float] = None
    # no unit, -V/T
    virial_ratio: float = None
    # [origin (Angstrom), dipole (debye), quadrupole XX XY XZ YY YZ ZZ (debye.Angstrom, not
    # traceless), octupole (debye.Angstrom^2),
    # hexadecapole (debye.Angstrom^3)] (cclib moments). cclib's documentation says atomic units, but
    # the values are in debye: dipole of H2CO -2.2237 = the "Debye" line of Gaussian, 2.178 = the
    # "Magnitude (Debye)" of ORCA; ORCA origin 0.0763 = 0.144222 bohr printed, converted to Angstrom
    moments: List[List[float]] = None # List[List[float]]
    # last SCF convergence values, as scf_targets (cclib scfvalues)
    SCF_values: List[float] = None
    # e, per atom
    Hirshfeld_partial_charges: List[float] = None # TODO : TO CHECK (Not sure for the type) + COMMENTED IN SCANLOG BUT USED IN CALC_ORB
    # conceptual DFT (data_enrichment.conceptual_dft): A, I, Chi, Eta, Omega in eV; DeltaN in
    # electrons (no unit, Chi / Eta); condensed Fukui indices in e per atom (charge differences)
    A: float = None # TODO : TO CHECK (Not sure for the type)
    I: float = None # TODO : TO CHECK (Not sure for the type)
    Chi: float = None # TODO : TO CHECK (Not sure for the type)
    Eta: float = None # TODO : TO CHECK (Not sure for the type)
    Omega: float = None # TODO : TO CHECK (Not sure for the type)
    DeltaN: float = None # TODO : TO CHECK (Not sure for the type)
    condensed_fplus_mulliken: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    condensed_fminus_mulliken: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    condensed_dual_mulliken: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    condensed_fplus_hirshfeld: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    condensed_fminus_hirshfeld: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    condensed_dual_hirshfeld: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    # e, per atom
    CM5_partial_charges: List[float] = None  # TODO : TO CHECK (Not found in scanlong & Not sure for the type)

class ResultsGeometry(CustomModel):
    """Geometry results: coordinates (Angstrom, flat list), nuclear repulsion energy,
    optimization status and convergence values.
    """
    # hartree, from the last geometry (scanlog.nuclear_repulsion_energy)
    nuclear_repulsion_energy_from_xyz: float = None
    OPT_DONE: bool = None
    # Angstrom, last geometry, flat list x1, y1, z1, x2...
    elements_3D_coords: List[float] = None
    # geometry convergence values of each step, as geometric_targets (cclib geovalues)
    geometric_values: List[List[float]] = None


class ResultsFreq(CustomModel):
    """Frequency results: thermochemistry (hartree), frequencies (cm-1), IR and Raman
    intensities, symmetries, displacements, polarizabilities, anharmonicity.
    """
    # hartree/(particle.K) (cclib entropy): 8.3227e-05 for H2CO = the 52.224 cal/(mol.K) of
    # Gaussian, and T S = 0.02481778 hartree printed by ORCA at 298.15 K
    entropy: float = None
    # enthalpy, free energy, zero-point energy, electronic + thermal energy: hartree/particle;
    # all but the zero-point correction include the electronic energy, as printed by the program
    enthalpy: float = None # TODO : TO CHECK (Not sure for the type)
    free_energy: float = None # TODO : TO CHECK (Not sure for the type)
    zero_point_energy: float = None # TODO : TO CHECK (Not sure for the type)
    electronic_thermal_energy: float = None # TODO : TO CHECK (Not sure for the type)
    # cm-1 (negative: imaginary)
    vibrational_freq: List[float] = None # TODO : TO CHECK (Not sure for the type)
    # bohr^3 (atomic units; H2CO 6.78, 14.09, 18.29: in Angstrom^3 they would be 7 times too large)
    polarizabilities: List[List[float]] = None # TODO : TO CHECK (Not sure for the type)
    # IR intensities, km/mol (Gaussian "IR Inten", ORCA "Int" column)
    vibrational_int: List[float] = None # TODO : TO CHECK (Not sure for the type)
    vibrational_sym: List[str] = None # TODO : TO CHECK (Not sure for the type)
    # normal modes as printed by the program: normalized Cartesian displacements, per atom (no
    # unit; cclib documents delta Angstrom)
    vibration_disp: List[List[List[float]]] = None # TODO : TO CHECK (Not sure for the type)
    # cm-1
    vibrational_anharms: List[List[float]] = None # TODO : TO CHECK (Not sure for the type)
    # Raman activities, Angstrom^4/Da (cclib vibramans)
    vibrational_raman: List[float] = None # TODO : TO CHECK (Not sure for the type)


class ResultsExcitedStates(CustomModel):
    """Excited state results: energies, oscillator and rotatory strengths, symmetries,
    excitation amplitudes and transition dipoles. The charge-transfer fields (Tozer lambda,
    d_ct, q_ct...) are not filled by the parser.
    """
    # cm-1 (cclib etenergies), NOT hartree: 33102.6 for the 4.1042 eV of the first state of H2CO
    et_energies: Union[List[float], Dict[str, Any]] = None # TODO : TO CHECK (Not sure for the type)
    # oscillator strengths, no unit
    et_oscs: List[float] = None # TODO : TO CHECK (Not sure for the type)
    et_sym : List[str] = None # TODO : TO CHECK (Not sure for the type)
    # <S^2> of the excited states of an open-shell reference (scanlog._unrestricted_states)
    et_s2: List[float] = None
    # ((occupied MO, spin), (virtual MO, spin), amplitude X, no unit)
    et_transitions: List[List[Tuple[Tuple[int, int], Tuple[int, int], float]]] = None # TODO : TO CHECK (Not sure for the type)
    # de-excitation amplitudes Y as (occupied, virtual, Y), when the log prints them
    # (Gaussian IOp(9/40)); empty lists otherwise (scanlog.split_deexcitations)
    et_deexcitations: List[List[Tuple[Tuple[int, int], Tuple[int, int], float]]] = None
    # rotatory strengths R(length), 10^-40 cgs (erg.esu.cm/gauss) as printed by Gaussian
    # (R(length) column) and ORCA ("1e40*cgs"); cclib documents "??"
    et_rot: List[float] = None # TODO : TO CHECK (Not sure for the type)
    # electric transition dipoles, e.bohr (Gaussian and ORCA "au")
    et_eldips: List[List[float]] = None # TODO : TO CHECK (Not sure for the type)
    # velocity transition dipoles <0|del|n>, atomic units (bohr^-1)
    et_veldips: List[List[float]] = None # TODO : TO CHECK (Not sure for the type)
    # magnetic transition dipoles, Bohr magnetons, with the sign printed by Gaussian (opposite of
    # the physical m: see data_enrichment.chiroptics.transition_dipole); R(length) =
    # -ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON et_eldips.et_magdips (HCFClBr, both programs)
    et_magdips: List[List[float]] = None # TODO : TO CHECK (Not sure for the type)
    # charge-transfer fields, not filled by the parser (computed in ComputedData: Lambda no unit,
    # d_CT pm, q_CT e)
    Tozer_lambda: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    d_ct: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    q_ct: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    mu_ct: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    e_barycenter: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    hole_barycenter: List[Any] = None # TODO : TO CHECK (Not sure for the type)
    # Spin-orbit coupling results of ORCA (parser_engine.orca_soc.read_orca_soc), None otherwise
    soc: Any = None


class Results(CustomModel):
    """``results`` section: wavefunction, geometry, frequency and excited state results."""
    wavefunction: ResultsWaveFunction = ResultsWaveFunction()
    geometry: ResultsGeometry = ResultsGeometry()
    freq: ResultsFreq = ResultsFreq()
    excited_states: ResultsExcitedStates = ResultsExcitedStates()


class LogData(CustomModel):
    """Everything read from one calculation step: metadata, molecule, computational details
    and results (see the module documentation).
    """
    metadata: Metadata = Metadata()
    molecule: Molecule = Molecule()
    comp_details: CompDetails = CompDetails()
    results: Results = Results()