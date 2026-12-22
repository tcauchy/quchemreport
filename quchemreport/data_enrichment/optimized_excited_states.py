"""Computations of the report: optimized excited states (energies, vertical emission,
emission and CPL spectra, phosphorescence, density differences).

Moved from compute.py, unchanged (step 7 of the review, 04/12/2026).
"""

from typing import List, Optional
from quchemreport.config.config import Config
from quchemreport.data_enrichment import spectra, transition_densities
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.utility_services.computed_data import ComputedData, Phosphorescence, PhosphorescenceSublevel
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services.settings import Settings
from quchemreport.data_enrichment.chiroptics import transition_dipole, gauge_disagreement, gauges_disagree
from quchemreport.utility_services.units import (NM_PER_CM, RADIATIVE_RATE_PER_F_CM1_SQUARED,
                                                 hartree_from_cm1_cclib)
from quchemreport.utility_services.naming import emitting_state_index, spin_letter, state_number
from quchemreport.data_enrichment.excited_states import _has_orbitals, add_dissymmetry, spectrum_fwhm
from quchemreport.utility_services import messages
from quchemreport.data_enrichment.section_status import mark
from quchemreport.data_enrichment.nto import X_NORM_COMPLETE_THRESHOLD
from quchemreport.data_enrichment.relaxed_states import emission_log, relaxed_state_groups


def compute_optimized_ES_emission_and_CPL_spectrum(computed_data: ComputedData, log_idx: int, emi_state: int, do_emi: bool,
                                              do_CPL: bool, range_cm: tuple[float, float] | None) -> None:
    
    """Emission and CPL spectra of one optimized excited state model.

    The emitting state is ``excited_state_number`` of the YAML file; one Gaussian band is
    drawn at its energy, from its oscillator (emission) and rotatory (CPL) strengths.

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
    emi_state : int
        Emitting state (1-based).
    do_emi, do_CPL : bool
    range_cm : (float, float) or None
        output.spectrum_range in cm-1 (settings.SpectrumSettings.range_cm), None: automatic.
    """
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    
    # Skip if data is missing
    if (
        et_transitions is None
        or emi_state is None
    ):
        return
    
    emi_index = emitting_state_index(emi_state, len(et_transitions))
    if emi_index is None:      # said once by conformity.check_emitting_states (step 11.3)
        return
    
    emi_energy = computed_data.results.excited_states.et_energies[log_idx][emi_index]
    emi_osc = computed_data.results.excited_states.et_oscs[log_idx][emi_index]
    # the gauge of the CD spectra (chiroptics.spectrum_rotatory_strengths; R(length) until 15/12/2026)
    et_rot = computed_data.derived.excited_states.spectrum_rotatory_strengths[log_idx]
    
    if et_rot is not None:
        emi_rotat = et_rot[emi_index]
    else:
        emi_rotat = 0.0

    td_start, td_end, numpts = spectra.spectrum_grid([emi_energy], spectrum_fwhm(computed_data), range_cm)
    
    if emi_osc == 0.0 :
        messages.note("the oscillator strength of the emitting state is zero: no emission spectrum.")
    else:
        # Calculating the Gaussian broadening based on wavenumbers
        heights = [spectra.absorption_heights([emi_osc], spectrum_fwhm(computed_data))]
        xvalues, emission_spectrum = spectra.gaussian_spectrum(td_start,td_end,numpts,[emi_energy],heights,spectrum_fwhm(computed_data))
        computed_data.derived.optimized_excited_states.xvalues[log_idx] = xvalues
        computed_data.derived.optimized_excited_states.emission_spectrum[log_idx] = emission_spectrum
        messages.info("Computing Emission Spectrum done")
    
    # If no Rotational strength in calculation, skip the CPL Spectrum
    if emi_rotat  == 0.0 :
        messages.note("the rotatory strength of the emitting state is zero or absent: no circularly "
                      "polarized luminescence (CPL) spectrum.")
        if do_CPL:
            mark(computed_data, "cpl_spectrum", "unavailable", "the rotatory strength of the emitting state is "
                 "zero or absent", computed_data.metadata.log_files[log_idx])
        return
    else:
        # Calculating the Gaussian broadening for the CPL Spectrum
        heights = spectra.CD_heights([emi_energy], [emi_rotat], spectrum_fwhm(computed_data))
        xvalues, CPL_spectrum = spectra.gaussian_spectrum(td_start,td_end,numpts,[emi_energy],[heights], spectrum_fwhm(computed_data))
        computed_data.derived.optimized_excited_states.CPL_spectrum[log_idx] = CPL_spectrum
        computed_data.derived.optimized_excited_states.xvalues[log_idx] = xvalues
        messages.info("Computing CPL Spectrum done")
        # The same band from the other gauge (audit finding F-SCI-3, 15/12/2026): one band, so the two
        # curves disagree exactly when the two R of the emitting state have opposite signs
        other = computed_data.derived.excited_states.other_gauge_rotatory_strengths[log_idx]
        if other is not None and emi_index < len(other):
            heights = spectra.CD_heights([emi_energy], [other[emi_index]], spectrum_fwhm(computed_data))
            _, CPL_other = spectra.gaussian_spectrum(td_start, td_end, numpts, [emi_energy], [heights],
                                                     spectrum_fwhm(computed_data))
            derived = computed_data.derived.optimized_excited_states
            derived.CPL_spectrum_other_gauge[log_idx] = CPL_other
            derived.CPL_rotatory_strengths[log_idx] = [float(emi_rotat), float(other[emi_index])]
            fraction, _ = gauge_disagreement(CPL_spectrum, CPL_other)
            derived.CPL_gauge_disagreement[log_idx] = fraction
            derived.CPL_gauges_disagree[log_idx] = gauges_disagree(fraction)
            if derived.CPL_gauges_disagree[log_idx] and computed_data.derived.excited_states.chiroptical[log_idx]:
                messages.warning(
                    f"CPL spectrum of {computed_data.metadata.log_files[log_idx]}: the rotatory strength of the "
                    f"emitting state has opposite signs in the length and velocity gauges ({float(emi_rotat):+.2f} "
                    f"and {float(other[emi_index]):+.2f}): the sign of the CPL is uncertain; the curve of the "
                    "other gauge is drawn dashed.")


def compute_phosphorescence(computed_data: ComputedData, log_idx: int, emi_state: int,
                            range_cm: tuple[float, float] | None) -> None:
    """Phosphorescence of an optimized triplet state from its spin-orbit coupled sublevels.

    Needs an ORCA excited state optimization of a triplet with ``dosoc true`` (type opt_es):
    at the optimized geometry, the three sublevels of the triplet (spin-orbit coupled states
    whose main component is that triplet) carry small oscillator strengths towards the ground
    state, which give the phosphorescence (vertical emission, one Gaussian band per sublevel).
    The radiative rate of each sublevel follows Strickler-Berg
    (units.RADIATIVE_RATE_PER_F_CM1_SQUARED); the sublevels,
    a fraction of cm-1 apart, are assumed in thermal equilibrium (room temperature), so the
    mean rate gives the radiative lifetime. Nothing is done when the emitting state is not a
    triplet or the log has no SOC data.

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
        Model index (type opt_es).
    emi_state : int
        ``excited_state_number`` of the YAML file (1-based, among all the states of the log).
    range_cm : (float, float) or None
        output.spectrum_range in cm-1 (settings.SpectrumSettings.range_cm), None: automatic.

    References
    ----------
    .. [1] S. J. Strickler, R. A. Berg, J. Chem. Phys. 1962, 37, 814, doi:10.1063/1.1733166, eq. 1
       (narrow band, refractive index 1 here; checked 08/12/2026).
    """
    soc = computed_data.results.excited_states.soc[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    emi_index = emitting_state_index(emi_state, len(et_sym)) if et_sym else None
    if soc is None or emi_index is None:
        return
    if spin_letter(et_sym[emi_index]) != "T":
        return
    label = f"T{state_number(et_sym, emi_index)}"
    sublevels = [PhosphorescenceSublevel(energy=s["energy"], fosc=s["fosc"],
                                         k_r=RADIATIVE_RATE_PER_F_CM1_SQUARED * s["fosc"] * s["energy"] ** 2)
                 for s in soc["states"][1:] if s["components"] and s["components"][0][1] == label]
    if not sublevels:
        messages.warning(f"no spin-orbit coupled sublevel of {label} found: no phosphorescence.")
        mark(computed_data, "phosphorescence", "unavailable", f"no spin-orbit coupled sublevel of {label}",
             computed_data.metadata.log_files[log_idx])
        return
    k_mean = sum(s.k_r for s in sublevels) / len(sublevels)
    energies = [s.energy for s in sublevels]
    td_start, td_end, numpts = spectra.spectrum_grid(energies, spectrum_fwhm(computed_data), range_cm)
    # Mean of the bands of the sublevels, as for k_r: a molecule in T1 is in one sublevel at a time (thermal equilibrium),
    # so its coefficient of stimulated emission is their mean. Until 17/12/2026 the bands were added, which gives the
    # absorption coefficient S0 -> T1, three times larger (Thomas Cauchy's decision; g_u = 3 in Strickler-Berg eq. 1).
    heights = [spectra.absorption_heights([s.fosc / len(sublevels) for s in sublevels], spectrum_fwhm(computed_data))]
    xvalues, spectrum = spectra.gaussian_spectrum(td_start, td_end, numpts, energies, heights, spectrum_fwhm(computed_data))
    computed_data.derived.optimized_excited_states.phosphorescence[log_idx] = Phosphorescence(
        state=label, sublevels=sublevels, k_r=k_mean, lifetime=1.0 / k_mean if k_mean > 0 else None,
        xvalues=xvalues, spectrum=spectrum)
    messages.info(f"Phosphorescence of {label}: {NM_PER_CM / min(energies):.0f} nm, mean k_r = {k_mean:.3g} s-1")


def _emitting_state_label(computed_data, log_idx, emi_index):
    """S1, T1... of the optimized state, as in the report (naming.state_label); the console wrote
    "S<global rank>" until 28/11/2026, "S1" for the T1 optimization of H2CO (review finding 1.13)."""
    from quchemreport.utility_services.naming import state_label
    sym = computed_data.results.excited_states.et_sym[log_idx]
    if sym and 0 <= emi_index < len(sym):
        return state_label(sym, emi_index)
    return f"state {emi_index + 1}"


def compute_optimized_ES_transitions_and_EDD(computed_data: ComputedData, ref_data: LogData, emi_state, log_idx, step, nproc):
    """Density difference, charge-transfer indices and dipole of the emitting state of one
    optimized excited state model (skipped for the text verbosity until it was removed, 10/12/2026).

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model whose orbitals are used: the optimized excited state itself when it has them,
        otherwise the ground-state reference (approximate, with a warning).
    emi_state : int
        Emitting state (1-based).
    log_idx : int
    step : float
    nproc : int
    """
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    
    # Skip if data is missing
    if (
        et_transitions is None
        or emi_state is None
    ):
        return
    
    emi_index = emitting_state_index(emi_state, len(et_transitions))
    if emi_index is None:      # said once by conformity.check_emitting_states (step 11.3)
        return

    emi_transition = et_transitions[emi_index]
    
    if ref_data is None:
        messages.warning("emission EDD skipped: no log file with MO coefficients for the reference.")
        mark(computed_data, "emission", "unavailable", "no log file with MO coefficients for the reference", computed_data.metadata.log_files[log_idx])
        return
    
    # Calculating Electronic density difference discretization and transition property (Tozer lambda and charge tranfer)
    messages.info("Calculating the emission electronic density difference of optimized excited states.")
    
    computed_data.derived.optimized_excited_states.Tozer_lambda[log_idx] = [None] * len(et_transitions)
    computed_data.derived.optimized_excited_states.d_ct[log_idx] = [None] * len(et_transitions)
    computed_data.derived.optimized_excited_states.q_ct[log_idx] = [None] * len(et_transitions)
    
    ## Discretization of all MO used in the transition
    ES_densities = None
    grid_X = None
    grid_Y = None
    grid_Z = None
    
    try:
        # Compute the TD_ouput with only the data for the emi_transition (only for the user-given state)
        deexc = computed_data.results.excited_states.et_deexcitations[log_idx]
        ES_densities, grid_X, grid_Y, grid_Z = transition_densities.ES_densities(
            ref_data, [emi_transition], grid_step=step, nproc=nproc,
            deexcitations=[deexc[emi_index]] if deexc and emi_index < len(deexc) else None)
    except MemoryError :
        messages.warning(f"not enough memory for the emission electron density difference (grid step {step} "
                         "bohr): no emission EDD, Lambda, d_CT and q_CT. Run the report on a node with more "
                         "memory.")
        mark(computed_data, "emission", "unavailable", f"not enough memory (grid step {step} bohr)",
             computed_data.metadata.log_files[log_idx])
    
    computed_data.derived.optimized_excited_states.ES_densities[log_idx] = ES_densities
    computed_data.derived.optimized_excited_states.grid_X[log_idx] = grid_X
    computed_data.derived.optimized_excited_states.grid_Y[log_idx] = grid_Y
    computed_data.derived.optimized_excited_states.grid_Z[log_idx] = grid_Z
    
    messages.info(f"\nComputing Optimized Excited State transition for {_emitting_state_label(computed_data, log_idx, emi_index)} done.")
    
    if ES_densities is not None and ES_densities[0] is None:
        messages.warning("no excitation amplitudes for the emitting state: no emission EDD.")
        mark(computed_data, "emission", "unavailable", "no excitation amplitudes for the emitting state",
             computed_data.metadata.log_files[log_idx])
        ES_densities = None

    if ES_densities is not None:
        # Transition density and dipole of the emission (same transition, from the excited state)
        eldips = computed_data.results.excited_states.et_eldips[log_idx]
        magdips = computed_data.results.excited_states.et_magdips[log_idx]
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        magdip = (magdips[emi_index] if magdips is not None and emi_index < len(magdips)
                  and computed_data.derived.excited_states.chiroptical[log_idx] else None)
        tdm = transition_dipole(ES_densities[0], eldips[emi_index] if eldips is not None and emi_index < len(eldips) else None,
                                et_sym[emi_index] if et_sym else None, emi_transition, magdip)
        es = computed_data.results.excited_states
        add_dissymmetry(tdm, es.et_rot[log_idx], emi_index,
                        computed_data.derived.excited_states.rotatory_strengths_velocity[log_idx],
                        es.et_veldips[log_idx], es.et_energies[log_idx])
        computed_data.derived.optimized_excited_states.transition_dipoles[log_idx] = [None] * len(et_transitions)
        computed_data.derived.optimized_excited_states.transition_dipoles[log_idx][emi_index] = tdm

    if ES_densities is None:
        return

    # Printed amplitudes of the emitting state incomplete: its density difference, Lambda, d_CT and q_CT are approximate.
    # Said here since 22/12/2026 (Codex review of 5ac4272..b190566, finding F3c): section_status counted the states of the
    # emission logs, every selected one, against the section of the vertical excitations, which has no density of them.
    norms = computed_data.derived.excited_states.amplitude_norms[log_idx]      # excited_states.compute_amplitude_norms
    norm = norms[emi_index] if norms is not None and emi_index < len(norms) else None
    if norm is not None and norm < X_NORM_COMPLETE_THRESHOLD:
        mark(computed_data, "emission", "approximate",
             f"{_emitting_state_label(computed_data, log_idx, emi_index)}: printed excitation amplitudes incomplete (sum of "
             f"the squared X minus that of the Y {norm:.3f}, below {X_NORM_COMPLETE_THRESHOLD})",
             computed_data.metadata.log_files[log_idx])

    # Extract the calculated values of the tozer_lambda, d_CT, Q_CT
    # Using ES_densities[0] instead of the index of the transition as ES_densities only contain the transition of index emi_index here
    computed_data.derived.optimized_excited_states.Tozer_lambda[log_idx][emi_index] = ES_densities[0].lambda_index
    computed_data.derived.optimized_excited_states.d_ct[log_idx][emi_index] = ES_densities[0].d_ct_pm
    computed_data.derived.optimized_excited_states.q_ct[log_idx][emi_index] = ES_densities[0].q_ct
    
    # TODO : TO CHECK : NOT USED FOR NOW
    # # Extract calculated values of Mu_CT and e- barycenter and hole barycenter
    # computed_data.derived.optimized_excited_states.mu_ct[emi_index] = ES_densities[emi_index].mu_ct_debye
    # computed_data.derived.optimized_excited_states.e-_barycenter[emi_index] = ES_densities[emi_index].electron_barycentre.tolist()
    # computed_data.derived.optimized_excited_states.hole_barycenter[emi_index] = ES_densities[emi_index].hole_barycentre.tolist()
    
    messages.info(f"Computing Optimized Excited State EDD for {_emitting_state_label(computed_data, log_idx, emi_index)} done")


def optimized_state_energy(total_energy: Optional[float], total_energy_method: Optional[str],
                           et_energies: Optional[List[float]], state: int) -> tuple[Optional[float], Optional[str]]:
    """Energy E_Sn(R_Sn) of the optimized excited state ``state`` (1-based, excited_state_number)
    of an opt_es / freq_es model: its SCF energy plus the excitation energy of that state.

    Returns
    -------
    (float or None, str or None)
        The energy in hartree, or None and the reason it is not computed.
    """
    if total_energy is None:
        return None, "no total energy"
    # The excitation energies of a TD-DFT/CIS log are relative to its SCF ground state. Not
    # measured for an MP2, double-hybrid or coupled-cluster ground state (no such excited-state
    # log in tests/data): left empty rather than guessed.
    if total_energy_method != "SCF":
        return None, f"the ground-state energy is a {total_energy_method} energy, not an SCF energy"
    if not et_energies or state > len(et_energies):
        return None, f"the log has no excited state {state}"
    # et_energies: cclib's cm-1, converted back with cclib's own factor (as printed in the log)
    return total_energy + hartree_from_cm1_cclib(et_energies[state - 1]), None


def compute_optimized_state_energies(computed_data: ComputedData, list_data_models: List[LogData],
                                     config: Config) -> None:
    """Energy of the optimized excited state of every opt_es / freq_es model
    (results.wavefunction.optimized_state_energy).

    Why (review finding 1.2, maintainer's decision of 03/12/2026): the total energy of an
    opt_es / freq_es log (cclib's last SCF energy) is the ground state at the excited-state
    geometry, E_S0(R_Sn), not the optimized state: the acetone OPT_ES1 of the review gave
    -192.89516 instead of E(TD) -192.78044 hartree. E_S0(R_Sn) is kept (vertical emission =
    E_Sn(R_Sn) - E_S0(R_Sn)) and E_Sn(R_Sn) is added here.

    E_Sn(R_Sn) = E_SCF + excitation energy of state n of the log (the last TD block, at the final
    geometry). Measured on the 12 opt_es / freq_es logs of tests/data on 03/12/2026 (Gaussian 09
    and ORCA 6.1; h2co S1 and T1, O2, acetone S1 and T1 with SOC; TDA): within 1.5e-6 hartree of
    the program's own value, Gaussian "Total Energy, E(TD-HF/TD-KS)" (excitation energies printed
    in eV with 4 decimals) and ORCA FINAL SINGLE POINT ENERGY. One formula for both programs.

    Limit: n indexes the states of the log, as everywhere excited_state_number is used. All the
    test logs give the optimized state; an ORCA job with singlets and triplets that optimizes an
    upper state is not checked (state crossings: Jablonski point of the review, later).
    """
    wavefunction = computed_data.results.wavefunction
    for i, log in enumerate(list_data_models):
        jobs = log.comp_details.general.job_type or []
        if not any("_es" in jb for jb in jobs):
            continue
        state = config.logfiles[log.metadata.config_idx].excited_state_number
        # External iteration: the SCF and the excitation energy are those of the last cycle, in the field of the excited
        # state; their sum is not the energy of the state, which is state_specific["total_energy"] (relaxed_states)
        if state is None or (log.comp_details.excited_states.state_specific or {}).get("method") == "external iteration":
            continue
        energy, reason = optimized_state_energy(wavefunction.total_molecular_energy[i],
                                                wavefunction.total_energy_method[i],
                                                computed_data.results.excited_states.et_energies[i], state)
        wavefunction.optimized_state_energy[i] = energy
        n_states = len(computed_data.results.excited_states.et_energies[i] or [])
        # a state that is not in the log was said once by conformity.check_emitting_states (step 11.3)
        if energy is None and emitting_state_index(state, n_states) is not None:
            messages.warning(f"{log.metadata.log_file}: energy of the optimized excited state {state} not "
                  f"computed ({reason}).")


def redundant_logs(computed_data: ComputedData, groups) -> tuple[set[int], set[int]]:
    """Logs of an optimized state (relaxed_states.relaxed_state_groups) whose emission and CPL spectra, and whose density
    difference, are left out when another log gives them (17/12/2026, F-SCI-6, part D).

    In a solvent the spectra come from the single point out of equilibrium (td_es) and not from the optimization, whose
    emission energy is in equilibrium (relaxed_states.emission_log): 0.4 eV apart for butadiene in water. The density
    difference of the single point is that of the optimization, at the same geometry: computed once. Without a td_es log
    nothing is left out."""
    without_spectra, without_densities = set(), set()
    for group, _ in groups:
        single_points = {i for i in group if "td_es" in computed_data.comp_details.general.job_type[i]}
        if not single_points:
            continue
        without_spectra |= set(group) - {emission_log(computed_data, group)}
        if set(group) - single_points:
            without_densities |= single_points
    return without_spectra, without_densities


def compute_optimized_excited_states(computed_data: ComputedData, list_data_models: List[LogData],
                                     ref_data: LogData, config: Config,
                                     compute_flags: ComputeFlags, step: float, settings: Settings) -> None:
    
    """Spectra, transitions and density differences of every optimized excited state model
    (types opt_es, freq_es).

    Parameters
    ----------
    computed_data : ComputedData
    list_data_models : list of LogData
    ref_data : LogData or None
    config : Config
    compute_flags : ComputeFlags
    step : float
    settings : Settings
        Settings of the report: nproc, spectrum range.
    """
    do_emi = compute_flags.compute_optimized_ES_emission_spectrum
    do_CPL = compute_flags.compute_optimized_ES_CPL_spectrum
    do_transitions_and_EDD = compute_flags.compute_optimized_ES_transitions_and_EDD
    
    # Skip if no output enabled
    if (
        do_emi == False
        and do_CPL == False
        and do_transitions_and_EDD == False
    ):
        return
    
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing Optimized Excited States")
    messages.info("=================================================================")
    
    without_spectra, without_densities = redundant_logs(
        computed_data, relaxed_state_groups(computed_data, config, [m.metadata.config_idx for m in list_data_models]))
    for log_idx,log in enumerate(list_data_models):
        log_file = log.metadata.log_file
        jobs = log.comp_details.general.job_type
        
        if not any("_es" in jb for jb in jobs):
            continue
        # no state (sp_es), or the last cycle of an external iteration: neither spectrum nor density difference
        if (not log.results.excited_states.et_energies
                or (log.comp_details.excited_states.state_specific or {}).get("method") == "external iteration"):
            continue
        
        emi_state = config.logfiles[log.metadata.config_idx].excited_state_number
        
        if (do_emi or do_CPL) and log_idx not in without_spectra:
            messages.info("\n-----------------------------------------------------------------")
            messages.info(" Compute : Computing Optimized Excited States : Absorption and CPL Spectrum")
            messages.info(f" (Source : {log_file})")
            messages.info("-----------------------------------------------------------------")
            
            compute_optimized_ES_emission_and_CPL_spectrum(computed_data, log_idx, emi_state, do_emi, do_CPL,
                                                      settings.spectra.range_cm)
        if do_emi:
            compute_phosphorescence(computed_data, log_idx, emi_state, settings.spectra.range_cm)
        
        
        if do_transitions_and_EDD and log_idx not in without_densities:
            messages.info("\n-----------------------------------------------------------------")
            messages.info(" Compute : Computing Optimized Excited States : Transition and EDD")
            messages.info(f" (Source : {log_file})")
            messages.info("-----------------------------------------------------------------")

            # The excitation amplitudes of this log refer to its own orbitals, at the optimized
            # excited state geometry: use them when the log has them (pop=full gfprint).
            orbitals = log if _has_orbitals(log) else ref_data
            if orbitals is log:
                messages.info(f"Emission EDD from the orbitals and geometry of {log_file}.")
            elif ref_data is not None:
                messages.warning(f"{log_file} has no MO coefficients or basis set (add pop=full gfprint to the "
                      "excited state optimization): the emission EDD, Lambda, d_CT and q_CT use the orbitals "
                      f"and geometry of the ground-state reference {ref_data.metadata.log_file} (approximate).")
                mark(computed_data, "emission", "approximate", "no MO coefficients in the log: density "
                     "difference from the orbitals and geometry of the ground-state reference", log_file)
            computed_data.derived.optimized_excited_states.orbitals_log_idx[log_idx] = next(
                (i for i, model in enumerate(list_data_models) if model is orbitals), None)

            compute_optimized_ES_transitions_and_EDD(computed_data, orbitals, emi_state, log_idx, step,
                                                     settings.nproc)
