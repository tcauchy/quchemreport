"""Computations of the report: conceptual DFT indices, condensed and 3D Fukui functions and the
single points of the ions they use.

Moved from compute.py, unchanged (step 7 of the review, 04/12/2026).
"""

from typing import List, Optional
import numpy as np
from quchemreport.data_enrichment import conceptual_dft, electron_count
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.data_enrichment.reference_roles import choose, n_electron_candidates
from quchemreport.utility_services.computed_data import ComputedData, FukuiData
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services.validated_data import ValidatedData
from quchemreport.utility_services.geometry import same_geometry
from quchemreport.utility_services import messages
from quchemreport.data_enrichment.spin_contamination import spin_state
from quchemreport.data_enrichment.section_status import mark


def compute_CDFT_global_indices(computed_data: ComputedData, ref_data: LogData, log_SP_plus: LogData, log_SP_minus: LogData,
                                neutral_plus: Optional[LogData] = None, neutral_minus: Optional[LogData] = None):
    
    """Conceptual DFT global indices and condensed Fukui functions of the neutral molecule.

    Electron affinity A, ionization potential I, electronegativity, hardness,
    electrophilicity and DeltaN, from the energies of the N-electron system of each ion (the
    reference, or the neutral molecule in the medium of that ion: n_electron_system) and of the single
    points with one more and one electron less, and condensed Fukui functions from their
    Mulliken and Hirshfeld charges (data_enrichment.conceptual_dft.CDFT_indices). Values that cannot
    be computed are None.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData
        Reference log.
    log_SP_plus : LogData or None
        Single point with one more electron (N+1).
    log_SP_minus : LogData or None
        Single point with one electron less (N-1).
    neutral_plus, neutral_minus : LogData or None
        N-electron system of the N+1 and N-1 single points; None for the reference. The two can be
        different logs, in different media when quality_control.checks.solvent is off: the global
        indices then combine two media (Codex review of 20/12/2026, open point).
    """
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing CDFT Global Indices")
    messages.info("=================================================================")

    # Compute the CDFT Indices for SP Plus, Minus and Dual if the data is available 
    # Corresponding values are set to None if the necessary data are
    # not available inside data_enrichment.conceptual_dft.CDFT_indices to compute them
    r = conceptual_dft.CDFT_indices(ref_data, log_SP_plus, log_SP_minus, neutral_plus, neutral_minus)
    A, I, Chi, Eta, Omega, DeltaN = r.A, r.I, r.chi, r.eta, r.omega, r.delta_n
    condensed_fplus_mulliken, condensed_fminus_mulliken, condensed_dual_mulliken = \
        r.fplus_mulliken, r.fminus_mulliken, r.dual_mulliken
    condensed_fplus_hirshfeld, condensed_fminus_hirshfeld, condensed_dual_hirshfeld = \
        r.fplus_hirshfeld, r.fminus_hirshfeld, r.dual_hirshfeld
    
    computed_data.results.wavefunction.A = A
    computed_data.results.wavefunction.I = I
    computed_data.results.wavefunction.Chi = Chi
    computed_data.results.wavefunction.Eta = Eta
    computed_data.results.wavefunction.Omega = Omega
    computed_data.results.wavefunction.DeltaN = DeltaN
    
    computed_data.results.wavefunction.condensed_fplus_mulliken = condensed_fplus_mulliken.tolist() if condensed_fplus_mulliken is not None else None
    computed_data.results.wavefunction.condensed_fminus_mulliken = condensed_fminus_mulliken.tolist() if condensed_fminus_mulliken is not None else None
    computed_data.results.wavefunction.condensed_dual_mulliken = condensed_dual_mulliken.tolist() if condensed_dual_mulliken is not None else None
    computed_data.results.wavefunction.condensed_fplus_hirshfeld = condensed_fplus_hirshfeld.tolist() if condensed_fplus_hirshfeld is not None else None
    computed_data.results.wavefunction.condensed_fminus_hirshfeld = condensed_fminus_hirshfeld.tolist() if condensed_fminus_hirshfeld is not None else None
    computed_data.results.wavefunction.condensed_dual_hirshfeld = condensed_dual_hirshfeld.tolist() if condensed_dual_hirshfeld is not None else None


def compute_fukui_functions(computed_data: ComputedData, ref_data: LogData, log_SP_plus: LogData,
                            log_SP_minus: LogData, step: float, precomputed_rho_opt: np.ndarray | None = None,
                            *, nproc: int) -> None:
    
    """Grids of the Fukui functions f+ (from SP plus), f- (from SP minus) and of the dual
    descriptor (when both exist).

    The single points must be at the geometry of the reference; the density of the
    reference computed for the MEP is reused when given.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model used for the grids.
    log_SP_plus, log_SP_minus : LogData or None
        Single points with N+1 and N-1 electrons.
    step : float
    precomputed_rho_opt : numpy.ndarray, optional
        Density of the reference on the same grid.
    nproc : int
        Threads of the grid computations (settings.Settings.nproc).
    """
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing Fukui Functions")
    messages.info("=================================================================")
    
    if ref_data is None:
        messages.warning("Fukui functions skipped: no log file with MO coefficients for the reference.")
        mark(computed_data, "fukui_functions", "unavailable", "no log file with MO coefficients for the reference")
        return
    for model in (ref_data, log_SP_plus, log_SP_minus):
        problem = electron_count.electron_count_error(model) if model is not None else None
        if problem:
            messages.warning(f"Fukui functions skipped ({model.metadata.log_file}): {problem}.")
            mark(computed_data, "fukui_functions", "unavailable", problem, model.metadata.log_file)
            return

    # The density of an ion is computed at its own coordinates on the grid of the reference:
    # a single point in another orientation (ORCA keeps the input orientation) gives a wrong
    # Fukui function, which the quality checks do not see (the nuclear repulsion does not
    # change with a rotation). H2CO cation rotated by 90 degrees: f- still integrates to one
    # electron, but its extrema are +-102 instead of +-0.3 e/bohr^3 (review finding 1.5,
    # 28/11/2026, tests/test_fukui_orientation.py). Energies and atomic charges do not depend
    # on the orientation: the CDFT indices and condensed Fukui functions are kept.
    if log_SP_plus is not None and not same_geometry(ref_data, log_SP_plus):
        messages.warning(f"Fukui function f+ skipped: {log_SP_plus.metadata.log_file} is not at the geometry "
              "and orientation of the reference.")
        mark(computed_data, "fukui_functions", "unavailable", "f+: the anion is not at the geometry and "
             "orientation of the reference", log_SP_plus.metadata.log_file)
        log_SP_plus = None
    if log_SP_minus is not None and not same_geometry(ref_data, log_SP_minus):
        messages.warning(f"Fukui function f- skipped: {log_SP_minus.metadata.log_file} is not at the geometry "
              "and orientation of the reference.")
        mark(computed_data, "fukui_functions", "unavailable", "f-: the cation is not at the geometry and "
             "orientation of the reference", log_SP_minus.metadata.log_file)
        log_SP_minus = None

    precomp_rho_opt = precomputed_rho_opt
    
    # Fukui dicretization for SP Plus if available
    if log_SP_plus is not None:
        messages.info("\n-----------------------------------------------------------------")
        messages.info(" Compute : Computing Fukui Functions : SP Plus")
        messages.info("-----------------------------------------------------------------")
        
        rho_voxels_SPp, grid_X_spp, grid_Y_spp, grid_Z_spp, precomp_rho_opt = conceptual_dft.fukui_function(
            ref_data,
            log_SP_plus,
            label=None,
            grid_step=step,
            nproc=nproc,
            precomputed_rho_opt=precomp_rho_opt
        )
        computed_data.derived.reactivity.fukui_functions.f_plus = FukuiData(
            rho_voxels_SPp,
            grid_X_spp,
            grid_Y_spp,
            grid_Z_spp
        )
    
    # Fukui dicretization for SP Minus if available
    if log_SP_minus is not None:
        messages.info("\n-----------------------------------------------------------------")
        messages.info(" Compute : Computing Fukui Functions : SP Minus")
        messages.info("-----------------------------------------------------------------")
        
        rho_voxels_SPm, grid_X_spm, grid_Y_spm, grid_Z_spm, precomp_rho_opt = conceptual_dft.fukui_function(
            ref_data,
            log_SP_minus,
            label=None,
            grid_step=step,
            nproc=nproc,
            precomputed_rho_opt=precomp_rho_opt
        )
        computed_data.derived.reactivity.fukui_functions.f_minus = FukuiData(
            rho_voxels_SPm,
            grid_X_spm,
            grid_Y_spm,
            grid_Z_spm
        )
    
    # Fukui dicretization for Dual if available
    if (
        log_SP_plus is not None
        and log_SP_minus is not None
    ):
        messages.info("\n-----------------------------------------------------------------")
        messages.info(" Compute : Computing Fukui Functions : Dual")
        messages.info("-----------------------------------------------------------------")
        
        rho_voxels_dual, grid_X_dual, grid_Y_dual, grid_Z_dual = conceptual_dft.dual_descriptor(ref_data,  rho_voxels_SPp, rho_voxels_SPm, grid_step=step)
        computed_data.derived.reactivity.fukui_functions.dual_descriptor = FukuiData(
            rho_voxels_dual,
            grid_X_dual,
            grid_Y_dual,
            grid_Z_dual
        )


def ion_single_point(list_data_models: List[LogData], charges: List[int], charge: int,
                     reference: LogData, warn_other_medium: bool = True) -> Optional[LogData]:
    """Log of the ion of a given charge for the CDFT indices and the Fukui functions.

    The conceptual DFT quantities are vertical: the ion at the geometry of the reference, in
    its medium. With several logs of that charge (an optimization of the ion next to its single
    point, the ion in the gas phase and in a solvent...), they are ranked, the YAML order
    breaking the ties:

    1. same geometry and orientation as the reference (geometry.same_geometry), same medium
       (implicit solvent or gas phase, scanlog.solvent_description);
    2. same geometry and orientation, another medium: taken with a warning;
    3. another geometry (only when quality_control.checks.nuclear_repulsion is off).

    The geometry comes first (Thomas Cauchy, 04/12/2026: the same geometry and the same
    orientation matter most; the Fukui grids need both, review finding 1.5). Another medium
    only happens when quality_control.checks.solvent is off; the warning keeps it visible.

    History: before 28/11/2026 the first log of that charge was taken silently (finding 1.5);
    until 04/12/2026 the medium was not looked at, so with a gas-phase reference and the
    cation both in the gas phase and in water, the first one in the YAML file was taken:
    I = 7.129 or 10.663 eV (Gaussian 09 SMD), 7.352 or 10.700 eV (ORCA 6.1 CPCM) for the same
    files (formaldehyde, docs/decisions/2026-12-04-solvent-consistency.md).

    Parameters
    ----------
    list_data_models : list of LogData
    charges : list of int
        Charge of each model (ValidatedData.charges).
    charge : int
    reference : LogData
    warn_other_medium : bool
        Warn when the ion is in another medium than the reference; compute_reactivity passes False and
        warns itself once it knows the N-electron system of the ion (n_electron_system).

    Returns
    -------
    LogData or None
    """
    candidates = [i for i, c in enumerate(charges) if c == charge and i < len(list_data_models)]
    if not candidates:
        return None
    medium = reference.comp_details.general.solvent

    def rank(i: int) -> tuple:
        """(other geometry, other medium): False first, so the best candidate is the smallest."""
        model = list_data_models[i]
        return (not same_geometry(reference, model), model.comp_details.general.solvent != medium)

    best = min(candidates, key=rank)      # min keeps the first of equal ranks: YAML order
    chosen = list_data_models[best]
    other_geometry, other_medium = rank(best)
    chosen_medium = chosen.comp_details.general.solvent
    if len(candidates) > 1:
        messages.note(f"{len(candidates)} logs have the charge {charge}; {chosen.metadata.log_file} "
              f"({chosen_medium}) is used for the CDFT indices and Fukui functions"
              + (" (none at the geometry of the reference)." if other_geometry else " (at the geometry of the reference)."))
    if other_medium and warn_other_medium:      # compute_reactivity says it after choosing the neutral (n_electron_system)
        messages.warning(f"the ion of charge {charge}, {chosen.metadata.log_file}, is in another medium "
              f"({chosen_medium}) than the reference ({medium}): the CDFT indices and Fukui functions mix "
              "the two media (quality_control.checks.solvent: false).")
    return chosen


def n_electron_system(computed_data: ComputedData, list_data_models: List[LogData], ion: Optional[LogData],
                      reference: LogData, name: str) -> tuple[Optional[LogData], Optional[str]]:
    """(N-electron system of the energy and charge differences with an ion, None), or (None, why none can be used)
    (role N of docs/decisions/2026-12-20-reference-roles.md, option (b) chosen by Thomas Cauchy on 20/12/2026).

    The neutral molecule in the medium and at the geometry (orientation included) of the ion, with the same kind of
    total energy: a ground-state optimization or frequencies, or a single point of the neutral molecule
    (reference_roles.n_electron_candidates), chosen by reference_roles.choose (1e-6 hartree; the flagged log wins a
    disagreement, with a note). When there is none, the reference, as before 20/12/2026: with an ion in another medium
    (quality_control.checks.solvent: false) the difference then mixes two media, which compute_reactivity says.

    Why: until 20/12/2026 the reference was the N-electron system of both ions whatever their medium. Formaldehyde,
    Gaussian 09 PBE0/6-31G(d) SMD (tests/data/gaussian/h2co): with the reference in the gas phase and the cation in water,
    I = 7.129 eV, while the neutral molecule in water at the same geometry (SP_SMD) gives 7.180 eV, the ionization energy
    in water; 7.129 = 7.180 + (-0.051) eV, the solvation energy of the neutral molecule
    (docs/decisions/2026-12-04-solvent-consistency.md). When no log fits, the fallback to the reference is not checked
    for geometry or kind of energy, only for the medium (Codex review of 20/12/2026, open point).

    Parameters
    ----------
    computed_data : ComputedData
    list_data_models : list of LogData
    ion : LogData or None
    reference : LogData
    name : str
        "anion" or "cation", for the messages.
    """
    if ion is None:
        return reference, None
    wavefunction = computed_data.results.wavefunction
    method, medium = ion.results.wavefunction.total_energy_method, ion.comp_details.general.solvent
    charge, multiplicity = reference.molecule.charge, reference.molecule.multiplicity
    here = [i for i in n_electron_candidates(computed_data)
            if (list_data_models[i].molecule.charge, list_data_models[i].molecule.multiplicity) == (charge, multiplicity)
            and list_data_models[i].comp_details.general.solvent == medium and same_geometry(list_data_models[i], ion)
            and wavefunction.total_energy_method[i] == method and wavefunction.total_molecular_energy[i] is not None]
    if not here:
        return reference, None
    config_indexes = [model.metadata.config_idx for model in list_data_models]
    chosen, reason = choose(computed_data, config_indexes, here, lambda i: wavefunction.total_molecular_energy[i],
                            f"energy of the neutral molecule for the {name}")
    return (list_data_models[chosen], None) if chosen is not None else (None, reason)


def _fukui_ion(computed_data: ComputedData, ion: Optional[LogData], neutral: Optional[LogData], reference: LogData,
               grid_model: LogData, fukui: str) -> Optional[LogData]:
    """The ion of a Fukui grid, or None when its N-electron system is a log in another medium than the orbitals of the
    grids (grid_model, role P): the grid would subtract the density of the neutral molecule in one medium from that of
    the ion in another (option (b) of 20/12/2026). With the reference as N-electron system (no neutral molecule in the
    medium of the ion), the grid is computed as before, the section marked approximate."""
    grid_medium = grid_model.comp_details.general.solvent
    if ion is None or neutral is reference or neutral.comp_details.general.solvent == grid_medium:
        return ion
    messages.warning(f"Fukui function {fukui} skipped: {ion.metadata.log_file} and the neutral molecule "
                     f"{neutral.metadata.log_file} are in {neutral.comp_details.general.solvent}, the orbitals of the grids "
                     f"in {grid_medium}.")
    mark(computed_data, "fukui_functions", "unavailable", f"{fukui}: the ion and its neutral molecule are in another "
         "medium than the orbitals of the grids", ion.metadata.log_file)
    return None


def compute_reactivity(computed_data: ComputedData, validated_data: ValidatedData, ref_data: LogData,
                       list_data_models: List[LogData], compute_flags: ComputeFlags, step: float,
                       precomputed_rho_opt: np.ndarray | None = None, *, nproc: int) -> None:
    """Conceptual DFT indices and Fukui functions, when requested.

    The single points are found by their charge: SP plus has the charge of the reference
    minus one (one more electron), SP minus the charge plus one.

    Parameters
    ----------
    computed_data : ComputedData
    validated_data : ValidatedData
    ref_data : LogData or None
        Model used for the grids.
    list_data_models : list of LogData
    compute_flags : ComputeFlags
    step : float
    precomputed_rho_opt : numpy.ndarray, optional
    nproc : int
        Threads of the grid computations (settings.Settings.nproc).
    """
    # Skip if doing neither CDFT Indices or Fukui Funcions
    if (
        compute_flags.compute_CDFT_global_indices == False
        and compute_flags.compute_fukui_functions == False
    ):
        return
    
    charge_ref = validated_data.charge_ref
    charges = validated_data.charges
    
    charge_SPm = charge_ref + 1
    charge_SPp = charge_ref - 1
    ref_log = list_data_models[validated_data.ref_log_file_idx]
    log_SP_plus = ion_single_point(list_data_models, charges, charge_SPp, ref_log, warn_other_medium=False)
    log_SP_minus = ion_single_point(list_data_models, charges, charge_SPm, ref_log, warn_other_medium=False)
    # N-electron system of each ion, in its medium (role N, 20/12/2026); None when the candidates disagree
    neutral_plus, reason_plus = n_electron_system(computed_data, list_data_models, log_SP_plus, ref_log, "anion")
    neutral_minus, reason_minus = n_electron_system(computed_data, list_data_models, log_SP_minus, ref_log, "cation")
    for reason, ion in ((reason_plus, "anion"), (reason_minus, "cation")):
        if reason:
            messages.warning(f"no N-electron system for the {ion}: {reason}.")
    for log, neutral in ((log_SP_plus, neutral_plus), (log_SP_minus, neutral_minus)):
        if log is not None and neutral is not None and log.comp_details.general.solvent != neutral.comp_details.general.solvent:
            messages.warning(f"the ion of charge {log.molecule.charge}, {log.metadata.log_file}, is in another medium "
                  f"({log.comp_details.general.solvent}) than the reference ({neutral.comp_details.general.solvent}), and no "
                  "log of the neutral molecule is in its medium: the CDFT indices and Fukui functions mix the two media "
                  "(quality_control.checks.solvent: false).")
    # Status of the sections (audit point B3): a missing ion leaves half of the indices and functions
    for flag, section in (("compute_CDFT_global_indices", "cdft_indices"),
                          ("compute_fukui_functions", "fukui_functions")):
        if not getattr(compute_flags, flag):
            continue
        for log, ion, charge in ((log_SP_plus, "anion", charge_SPp), (log_SP_minus, "cation", charge_SPm)):
            if log is None:
                mark(computed_data, section, "unavailable", f"no single point of the {ion} (charge {charge})")
        for log, neutral, reason in ((log_SP_plus, neutral_plus, reason_plus), (log_SP_minus, neutral_minus, reason_minus)):
            if reason:
                mark(computed_data, section, "unavailable", reason)
            elif log is not None and log.comp_details.general.solvent != neutral.comp_details.general.solvent:
                mark(computed_data, section, "approximate", "the ion is in another medium than the reference "
                     "(quality_control.checks.solvent: false)", log.metadata.log_file)

    # Spin state of the ions: shown beside I and A; a contaminated ion or reference makes the section approximate
    # (audit finding F-SCI-4; the warning itself is given once per log by compute_spin_states)
    computed_data.derived.reactivity.anion_spin = spin_state(log_SP_plus)
    computed_data.derived.reactivity.cation_spin = spin_state(log_SP_minus)
    if log_SP_plus is not None and neutral_plus is not None:
        computed_data.derived.reactivity.anion_neutral_log_file = neutral_plus.metadata.log_file
    if log_SP_minus is not None and neutral_minus is not None:
        computed_data.derived.reactivity.cation_neutral_log_file = neutral_minus.metadata.log_file
    for flag, section in (("compute_CDFT_global_indices", "cdft_indices"),
                          ("compute_fukui_functions", "fukui_functions")):
        neutrals = [m for m in (neutral_plus, neutral_minus) if m is not None and m is not ref_log]
        for state in [spin_state(m) for m in [ref_log] + neutrals] + [spin_state(log_SP_plus), spin_state(log_SP_minus)]:
            if getattr(compute_flags, flag) and state is not None and state.contaminated:
                mark(computed_data, section, "approximate", f"spin contamination, <S^2> = {state.s2:.4f} instead of "
                     f"{state.pure_s2:.2f}", state.log_file)

    # An ion without an N-electron system (its candidates disagree) gives nothing
    ion_plus = log_SP_plus if neutral_plus is not None else None
    ion_minus = log_SP_minus if neutral_minus is not None else None

    # Compute CDFT global indices (energies and charges of each ion and of its N-electron system)
    if compute_flags.compute_CDFT_global_indices:
        compute_CDFT_global_indices(computed_data, ref_log, ion_plus, ion_minus, neutral_plus, neutral_minus)

    # Compute Fukui Functions. The density of the N-electron system on the grid is that of the orbitals of the grids
    # (ref_data, role P, in the medium of the reference): an ion whose N-electron system is in another medium gives no
    # Fukui grid (option (b) of 20/12/2026): the difference would combine two media
    if compute_flags.compute_fukui_functions:
        if ref_data is not None:
            ion_plus = _fukui_ion(computed_data, ion_plus, neutral_plus, ref_log, ref_data, "f+")
            ion_minus = _fukui_ion(computed_data, ion_minus, neutral_minus, ref_log, ref_data, "f-")
        compute_fukui_functions(computed_data, ref_data, ion_plus, ion_minus, step, precomputed_rho_opt=precomputed_rho_opt,
                                nproc=nproc)
