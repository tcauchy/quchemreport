"""Computations of the report: vertical excited states (selection, absorption and CD spectra,
transitions, density differences, NTO, rotatory strengths in the velocity gauge).

Moved from compute.py, unchanged (step 7 of the review, 04/12/2026).
"""

from typing import List, Optional, Tuple
import numpy as np
from quchemreport.config.config import Config
from quchemreport.data_enrichment import spectra, transition_densities
from quchemreport.data_enrichment.nto import amplitude_norm, build_nto_pairs, X_NORM_COMPLETE_THRESHOLD
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.utility_services.computed_data import ComputedData, NTOState, PrintingLimits
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services.settings import Settings
from quchemreport.utility_services.parameters import (SPECTRUM_FWHM, SELECTION_BAND_SHARE,
                                                       SELECTION_MAX_STATES,
                                                       PRINTED_AMPLITUDE_VALUES_CUTOFF,
                                                       PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF)
from quchemreport.utility_services.units import NM_PER_CM
from quchemreport.data_enrichment import state_selection
from quchemreport.data_enrichment.chiroptics import (transition_dipole, rotatory_strengths_velocity,
                                                     spectrum_rotatory_strengths, other_gauge_rotatory_strengths,
                                                     gauge_disagreement, gauges_disagree,
                                                     dissymmetry_factor, dissymmetry_factor_velocity)
from quchemreport.utility_services.geometry import same_geometry
from quchemreport.utility_services import messages
from quchemreport.data_enrichment.section_status import mark
from quchemreport.utility_services import naming


def smallest_printed_amplitude(transitions, deexcitations, package):
    """Smallest |amplitude| of a log (excitations X and de-excitations Y, every state) as the log
    prints it, or None without a finite amplitude (ORCA full TD-DFT: cclib gives NaN).

    cclib multiplies the amplitudes of a restricted Gaussian calculation by sqrt(2), so that the
    sum of X^2 of a state is 1 (nto.X_NORM_COMPLETE_THRESHOLD); Gaussian applies its cutoff to the
    printed value: h2co S4, 5->11 printed 0.07329 with IOp(9/40=4), 0.1036 in cclib, not printed by
    default (studies/2026-12-08-amplitude-completeness). ORCA and unrestricted Gaussian amplitudes
    are as printed."""
    states = list(transitions or []) + list(deexcitations or [])
    values = [abs(c) for state in states for _, _, c in (state or []) if np.isfinite(c)]
    if not values:
        return None
    restricted = all(start[1] == 0 and end[1] == 0 for state in states for start, end, _ in (state or []))
    scale = np.sqrt(2.0) if (package == "gaussian" and restricted) else 1.0
    return float(min(values) / scale)


def checked_print_cutoff(cutoff, transitions, deexcitations, package, log_name):
    """Printing cutoff of the amplitudes of a log (scanlog.amplitude_print_cutoff), checked against
    its amplitudes; None when the log has no finite amplitude or the program is not known.

    A printed amplitude below the cutoff read from the input means that the input was not read
    as the program did (a keyword spelled otherwise): a warning, and the smallest printed amplitude
    instead, as ``{"quantity": "abs", "value": smallest, "source": "smallest printed amplitude"}``.
    The cutoff is given in the computational details (Thomas Cauchy, 08/12/2026,
    docs/decisions/2026-12-08-amplitude-threshold.md)."""
    smallest = smallest_printed_amplitude(transitions, deexcitations, package)
    if smallest is None or not cutoff:
        return None
    # the log prints 5 decimals (Gaussian) or 6 (ORCA): 1e-5 of rounding allowed
    printed = smallest * smallest if cutoff["quantity"] == "weight" else smallest
    if printed < cutoff["value"] - 1e-5:
        messages.warning(f"{log_name}: an excitation amplitude ({smallest:.5f}) is below the printing cutoff "
                         f"read from the input ({cutoff['source'] or 'default'}: {cutoff['value']:g}); the "
                         "computational details give the smallest printed amplitude instead.")
        return {"quantity": "abs", "value": smallest, "source": "smallest printed amplitude"}
    return dict(cutoff)


def printing_limits(cutoff, package):
    """What the printing cutoff of the amplitudes of a log makes approximate (PrintingLimits), or None when
    nothing is (|c| cutoff at or below PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF) and without amplitudes.

    Why (Thomas Cauchy, 14/12/2026; parameters.PRINTED_AMPLITUDE_VALUES_CUTOFF, studies/2026-12-14-full-tddft-
    printing-cutoff): the pictures and values of the excited states are built from the printed amplitudes,
    X (and Y in full TD-DFT); above |c| = 1e-3 the density differences, Lambda, d_CT, the norm and the NTO are
    approximate; between 1e-4 and 1e-3 only the transition densities are, which are linear in the
    amplitudes and add thousands of small ones. Measured for Gaussian full TD-DFT and TDA and ORCA TDA (ORCA
    without TDA gives no signed amplitude: checked_print_cutoff is then None). The status of the sections
    (section_status.finalize, which also warns, for the sections the report has) and the captions of the
    report say so.

    Parameters
    ----------
    cutoff : dict or None
        checked_print_cutoff of the log: {"quantity": "abs" (Gaussian |c|) or "weight" (ORCA c^2), "value",
        "source"}.
    package : str
        cclib package name of the log.
    """
    if not cutoff or cutoff.get("quantity") not in ("abs", "weight"):
        return None
    value = float(cutoff["value"])
    amplitude = value if cutoff["quantity"] == "abs" else float(np.sqrt(value))
    # relative margin: sqrt(1e-6) is 0.001 within rounding, and tprint 1e-6 must count as 1e-3
    above = lambda threshold: amplitude > threshold * (1 + 1e-9)      # noqa: E731
    limits = PrintingLimits(cutoff=value, quantity=cutoff["quantity"], package=str(package or "").lower(),
                            values=above(PRINTED_AMPLITUDE_VALUES_CUTOFF),
                            transition_density=above(PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF))
    return limits if limits.transition_density else None


def add_dissymmetry(tdm, et_rot, k, r_velocity=None, veldips=None, energies=None):
    """Dissymmetry factors of state k, stored in its transition dipole dict when the molecule is chiral
    (magnetic dipole drawn): "dissymmetry_length" = 4 R(length) / D(length) (chiroptics.dissymmetry_factor,
    the g of the arrows drawn) and "dissymmetry_velocity" = 4 R(velocity) / D(velocity)
    (chiroptics.dissymmetry_factor_velocity); None when a value is missing. Computed by the report until
    30/11/2026 (review step 4d); one key "dissymmetry" (length) until 15/12/2026 (audit finding F-SCI-3)."""
    if tdm is None or tdm.get("magnetic") is None:
        return
    at = lambda values: values[k] if values is not None and k < len(values) else None
    tdm["dissymmetry_length"] = dissymmetry_factor(at(et_rot), tdm["dipole"])
    tdm["dissymmetry_velocity"] = dissymmetry_factor_velocity(at(r_velocity), at(veldips), at(energies))


def compute_velocity_rotatory_strengths(computed_data: ComputedData):
    """Rotatory strengths in the velocity gauge of every log (chiroptics.rotatory_strengths_velocity),
    shown next to R(length) in the transitions tables and used for the sign warning of g.
    Computed by the report until 30/11/2026 (review step 4d)."""
    es = computed_data.results.excited_states
    derived = computed_data.derived.excited_states
    for log_idx in range(len(es.et_energies)):
        derived.rotatory_strengths_velocity[log_idx] = rotatory_strengths_velocity(
            es.et_energies[log_idx], es.et_veldips[log_idx], es.et_magdips[log_idx])
        # the gauge of the CD and CPL spectra, from the method (audit finding F-SCI-3, 15/12/2026)
        derived.spectrum_rotatory_strengths[log_idx], derived.spectrum_gauge[log_idx] = spectrum_rotatory_strengths(
            es.et_rot[log_idx], derived.rotatory_strengths_velocity[log_idx],
            computed_data.comp_details.excited_states.method[log_idx])
        derived.other_gauge_rotatory_strengths[log_idx] = other_gauge_rotatory_strengths(
            es.et_rot[log_idx], derived.rotatory_strengths_velocity[log_idx], derived.spectrum_gauge[log_idx])


def compute_amplitude_norms(computed_data: ComputedData):
    """Completeness of the printed excitation amplitudes of every state of every log
    (derived.excited_states.amplitude_norms, nto.amplitude_norm): 1 when every amplitude is printed, less when the
    program left the small ones out; below nto.X_NORM_COMPLETE_THRESHOLD the pictures and values built
    from them are approximate (warning of the report, status of the section).

    Computed once here since 10/12/2026 (audit point E1): the report (incomplete_amplitudes_warning,
    which prints it) and section_status computed it each, the first without the non-finite
    amplitudes, the second without the NaN only (cclib gives NaN for the coefficients of ORCA without
    TDA, never an infinity, so they agreed). The NTO use the same definition (nto.build_nto_pairs).

    None for a state without any finite amplitude, since 10/12/2026 (Thomas Cauchy, point_E1/PLAN.md
    section 11 b): ORCA without TDA prints the weights of the excitations without their coefficients,
    which cclib gives as NaN; the sum over no amplitude was 0.0, read as "incomplete", and the status of
    the section said "printed excitation amplitudes incomplete" for every state of such a log (H2CO,
    orca6/h2co/TD_noTDA.out: states 1-5), whereas nothing is missing: the coefficients are not printed
    at all, which the table of the transitions says (N/A).

    Since 10/12/2026 the sum is sum X^2 - sum Y^2 when the log prints de-excitations Y
    (nto.amplitude_norm, the one definition, also for the NTO): H2CO TD_T T2 1.0351 -> 0.9937.
    """
    es = computed_data.results.excited_states
    for i, transitions in enumerate(es.et_transitions):
        if transitions:
            deexcitations = es.et_deexcitations[i] or []
            computed_data.derived.excited_states.amplitude_norms[i] = [
                amplitude_norm(state, deexcitations[k] if k < len(deexcitations) else ())
                for k, state in enumerate(transitions)]


def spectrum_fwhm(computed_data):
    """FWHM of the Gaussian bands of the spectra (cm-1): output.spectrum_fwhm, or the default
    of parameters.SPECTRUM_FWHM."""
    return computed_data.metadata.spectrum_fwhm or SPECTRUM_FWHM


def select_excited_states_indices(computed_data: ComputedData, log_idx, selection_mode="dominant_only", n=5, osc_threshold=0.1, rot_threshold=10, selection=None):
    """Indexes (0-based) of the excited states shown in the report.

    - ``"relevant"``: data_enrichment.state_selection, with the options of selection
      (config ExcitedStatesSelection: band_share, max_selected_states, states); the reasons
      are stored in derived.excited_states.selection_reasons;
    - ``"all_states"``: all the states;
    - ``"first_n"``: the first n states;
    - ``"dominant_only"``: the first five states, then the states with an oscillator
      strength above osc_threshold or a rotatory strength above rot_threshold (a missing
      criterion, e.g. no rotatory strengths in the log, is ignored).

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
        Model index.
    selection_mode : str, optional
    n : int, optional
    osc_threshold : float, optional
    rot_threshold : float, optional
        In 10^-40 erg.esu.cm.

    Returns
    -------
    list of int

    Raises
    ------
    ValueError
        Unknown selection mode.
    """
    
    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    oscs = computed_data.results.excited_states.et_oscs[log_idx]
    # the CD bands of the drawn spectrum (gauge: chiroptics.spectrum_rotatory_strengths; R(length) until 15/12/2026)
    rots = computed_data.derived.excited_states.spectrum_rotatory_strengths[log_idx]
    
    if et_energies == None:
        return []
    # A missing criterion (e.g. no rotatory strengths in the log) is ignored
    # instead of discarding every state.
    oscs = oscs if isinstance(oscs, (list, tuple)) else []
    rots = rots if isinstance(rots, (list, tuple)) else []
    
    n_states = len(et_energies)

    if selection_mode == "relevant":
        options = dict(oscs=oscs if len(oscs) == n_states else None,
                       rots=rots if len(rots) == n_states else None,
                       soc=computed_data.results.excited_states.soc[log_idx],
                       fwhm=spectrum_fwhm(computed_data),
                       band_share=selection.band_share if selection else SELECTION_BAND_SHARE,
                       forced=selection.states if selection else ())
        cap = selection.max_selected_states if selection else SELECTION_MAX_STATES
        symmetries = computed_data.results.excited_states.et_sym[log_idx] or [""] * n_states
        reasons = state_selection.relevant_states(et_energies, symmetries, max_selected=cap, **options)
        dropped = state_selection.dropped_by_cap(et_energies, symmetries, reasons, **options)
        computed_data.derived.excited_states.selection_reasons[log_idx] = reasons
        computed_data.derived.excited_states.selection_dropped[log_idx] = dropped
        if dropped:
            messages.warning(f"selection of the excited states capped at {cap} (selection.max_selected_states): "
                  f"{len(dropped)} more state(s) left out.")
        return sorted(reasons)

    if selection_mode == "all_states":
        return list(range(n_states))
    
    elif selection_mode == "first_n":
        return list(range(min(n, n_states)))

    elif selection_mode == "dominant_only":
        selected = []

        for i in range(n_states):
            if i < 5:
                selected.append(i)
                continue

            osc_i = oscs[i] if i < len(oscs) else None
            try:
                if osc_i is not None and float(osc_i) > osc_threshold:
                    selected.append(i)
                    continue
            except (ValueError, TypeError):
                pass

            if i >= len(rots):
                continue
            rot_i = rots[i]
            if rot_i == "N/A":
                selected.append(i)
                continue
            try:
                if abs(float(rot_i)) > rot_threshold:
                    selected.append(i)
            except (ValueError, TypeError):
                pass

        return sorted(set(selected))
    
    else:
        raise ValueError(f"Unknown selection_mode: {selection_mode}")


def compute_ES_absorption_and_CD_spectrum(computed_data: ComputedData, log_idx: int, do_abso: bool, do_cd: bool,
                                    range_cm: tuple[float, float] | None) -> None:
    """Absorption and CD spectra of one TD model (Gaussian broadening, output.spectrum_fwhm in cm-1).

    The range covers the transitions with 9000 cm-1 margins (5000 to 100000 cm-1). No
    spectrum is computed when all oscillator (or rotatory) strengths are zero.

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
    do_abso, do_cd : bool
    range_cm : (float, float) or None
        output.spectrum_range in cm-1 (settings.SpectrumSettings.range_cm), None: automatic.
    """
    if do_abso and do_cd:
        messages.info("Calculating the UV absorption and CD spectrum.")
    elif do_abso:
        messages.info("Calculating the UV absorption spectrum.")
    elif do_cd:
        messages.info("Calculating the CD spectrum.")
    else:
        return

    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
    # the gauge chosen from the method (chiroptics.spectrum_rotatory_strengths; R(length) until 15/12/2026)
    et_rotats = computed_data.derived.excited_states.spectrum_rotatory_strengths[log_idx]
    
    # Skip if no data
    if (
        et_energies is None
        or et_oscs is None
    ):
        return 
    
    # If all oscillators are 0, skip everything
    if et_oscs.count(0.0) == len(et_oscs):
        messages.note("all the oscillator strengths are zero (forbidden transitions only): no absorption "
                      "spectrum.")
        mark(computed_data, "absorption_spectrum", "unavailable", "all the oscillator strengths are zero",
             computed_data.metadata.log_files[log_idx])
        return
    
    # If Rotational strength in calculation treat Circular Dichroism      
    if et_rotats == None:
        et_rotats = []

    if len(et_energies) == 0:
        return
    td_start, td_end, numpts = spectra.spectrum_grid(et_energies, spectrum_fwhm(computed_data), range_cm)

    # Calculating the Gaussian broadening based on wavenumbers
    heights = [spectra.absorption_heights(et_oscs, spectrum_fwhm(computed_data))]
    xvalues, absorption_spectrum = spectra.gaussian_spectrum(td_start,td_end,numpts,et_energies,heights,spectrum_fwhm(computed_data))
    computed_data.derived.excited_states.xvalues[log_idx] = xvalues
    computed_data.derived.excited_states.absorption_spectrum[log_idx] = absorption_spectrum
    
    if (
        len(et_rotats) == 0 
        or et_rotats.count(0.0) == len(et_rotats)
    ):
        messages.note("all the rotatory strengths are zero or absent: no circular dichroism spectrum.")
        if do_cd:
            mark(computed_data, "cd_spectrum", "unavailable", "all the rotatory strengths are zero or absent",
                 computed_data.metadata.log_files[log_idx])
        return
    
    heights = spectra.CD_heights(et_energies, et_rotats, spectrum_fwhm(computed_data))
    xvalues, CD_spectrum = spectra.gaussian_spectrum(td_start,td_end,numpts,et_energies,[heights], spectrum_fwhm(computed_data))
    computed_data.derived.excited_states.xvalues[log_idx] = xvalues
    computed_data.derived.excited_states.CD_spectrum[log_idx] = CD_spectrum

    # The same curve from the other gauge, and whether the two contradict each other (audit finding F-SCI-3,
    # 15/12/2026): the sign of a band that changes with the gauge is uncertain, which the report shows
    derived = computed_data.derived.excited_states
    other = derived.other_gauge_rotatory_strengths[log_idx]
    if other is not None and len(other) == len(et_energies):
        heights = spectra.CD_heights(et_energies, other, spectrum_fwhm(computed_data))
        _, CD_other = spectra.gaussian_spectrum(td_start, td_end, numpts, et_energies, [heights],
                                                spectrum_fwhm(computed_data))
        derived.CD_spectrum_other_gauge[log_idx] = CD_other
        fraction, where = gauge_disagreement(CD_spectrum, CD_other)
        derived.gauge_disagreement[log_idx] = fraction
        derived.gauge_disagreement_cm[log_idx] = float(xvalues[where]) if where is not None else None
        derived.CD_gauges_disagree[log_idx] = gauges_disagree(fraction)
        if derived.CD_gauges_disagree[log_idx] and derived.chiroptical[log_idx]:
            messages.warning(
                f"CD spectrum of {computed_data.metadata.log_files[log_idx]}: the length and velocity gauges give "
                f"opposite signs for a band of {100 * fraction:.0f} % of the largest "
                f"({NM_PER_CM / derived.gauge_disagreement_cm[log_idx]:.0f} nm): its sign is uncertain; the curve "
                f"of the other gauge is drawn dashed.")


def compute_ES_transitions_and_EDD(computed_data: ComputedData, ref_data: Optional[LogData], config: Config, log_idx: int,
                                   step: float, nproc: int, refused: Optional[str] = None) -> None:
    """Electron density differences, charge-transfer indices and transition dipoles of the
    selected excited states of one TD model.

    The orbitals of the excitation amplitudes are put on the grid
    (data_enrichment.transition_densities.ES_densities), which gives for each selected state the density
    difference, the Tozer Lambda index, the charge-transfer distance d_CT and charge q_CT, and the
    dipoles drawn in the pictures (ground state, overlap, charge-transfer and electric transition
    dipoles). States without excitation amplitudes in the log are skipped with a warning.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model whose orbitals are used (see _td_orbitals).
    config : Config
    log_idx : int
    step : float
        Grid step (bohr).
    nproc : int
        Number of threads of the grids.
    refused : str, optional
        Why the TD log has none (_td_orbitals).
    """
    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
    et_rotats = computed_data.results.excited_states.et_rot[log_idx]
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    et_magdips_raw = computed_data.results.excited_states.et_magdips[log_idx]
    et_eldips_raw = computed_data.results.excited_states.et_eldips[log_idx]
    
    # Skip if missing data
    if (
        et_energies is None
        or et_oscs is None
        or et_sym is None
    ):
        return

    # The selection needs only the energies and strengths: made before the grids, so that the
    # table of full and si reports shows the selected states even without MO coefficients
    # (review finding 1.3, 04/12/2026; it was made after data_enrichment.transition_densities.ES_densities
    # before)
    selection = config.output.include.excited_states.selection
    selected_indices = select_excited_states_indices(computed_data, log_idx, selection_mode=selection.mode,
                                                     n=selection.first_n, selection=selection)
    computed_data.derived.excited_states.selected_indices[log_idx] = [int(k) for k in selected_indices]
    # The selected states and their reasons in quchemreport.log (audit point E4, 07/12/2026)
    sym = computed_data.results.excited_states.et_sym[log_idx]
    reasons = computed_data.derived.excited_states.selection_reasons[log_idx] or {}
    names = [naming.state_name(sym, k)
             + (f" ({'; '.join(reasons[k])})" if k in reasons else "") for k in selected_indices]
    messages.debug(f"Excited states selected in {computed_data.metadata.log_files[log_idx]} (selection mode "
                   f"{selection.mode}): " + (", ".join(names) or "none"))

    # The dipoles only give arrows of the (optional) dipole pictures: their absence
    # (e.g. ORCA read by a cclib without our transition dipole change, README) must not stop the EDD.
    if et_eldips_raw is None and not refused:
        messages.note("no electric transition dipoles in the log (e.g. ORCA): no ELDIP arrow.")
    
    if not refused:
        messages.info("Calculating the electronic density differences.")
    
    if et_rotats is None:
        et_rotats = []
    if et_transitions is None:
        et_transitions = []

    # TOOD : TO REMOVE : N/A replace by None
    # computed_data.derived.excited_states.Tozer_lambda = ["N/A"] * len(et_energies)
    # computed_data.derived.excited_states.d_ct = ["N/A"]* len(et_energies) 
    # computed_data.derived.excited_states.q_ct = ["N/A"] * len(et_energies)
    # TODO : TO CHECK : NOT USED FOR NOW
    # computed_data.derived.excited_states.mu_ct = ["N/A"] * len(et_energies)
    # computed_data.derived.excited_states.e_barycenter = ["N/A"] * len(et_energies)
    # computed_data.derived.excited_states.hole_barycenter = ["N/A"] * len(et_energies)    
    
    
    ## Discretization of the MO used in the transitions of the selected states: only them are read
    ## below and drawn (audit finding F-ENG-2, 14/12/2026; every state had its grids before)
    ES_densities = None
    grid_X = None
    grid_Y = None
    grid_Z = None
    missing = [k + 1 for k, t in enumerate(et_transitions) if len(t) == 0]
    if missing:
        messages.warning(f"no excitation amplitudes in the log for the state(s) {missing}: "
              "no EDD, Lambda, d_CT and q_CT for them.")
        mark(computed_data, "excited_states", "unavailable", f"no excitation amplitudes for the state(s) {missing}",
             computed_data.metadata.log_files[log_idx])
    # ORCA without TDA prints the weights of the excitations, not their coefficients: cclib
    # gives NaN, and data_enrichment.transition_densities.ES_densities returns no density for these states.
    # Said since 04/12/2026 (review finding 1.3: the EDD were missing without a message).
    weights_only = [k + 1 for k, t in enumerate(et_transitions) if len(t) and all(np.isnan(c) for _, _, c in t)]
    if weights_only:
        messages.warning(f"the log gives the weights of the excitations without their coefficients for the "
              f"state(s) {weights_only} (ORCA without TDA): no EDD, Lambda, d_CT and q_CT for them.")
        mark(computed_data, "excited_states", "unavailable", f"weights of the excitations without their "
             f"coefficients for the state(s) {weights_only} (ORCA without TDA)",
             computed_data.metadata.log_files[log_idx])
    # The TD log has no orbitals of its amplitudes (_td_orbitals): no density, Lambda, d_CT or q_CT; after the warnings
    # above on the states without signed amplitudes, which the table uses too (Codex review of 5cab15b, F2)
    if refused:
        mark(computed_data, "excited_states", "unavailable", refused, computed_data.metadata.log_files[log_idx])
        return
    try:
        ES_densities, grid_X, grid_Y, grid_Z = transition_densities.ES_densities(
            ref_data, et_transitions, grid_step=step, nproc=nproc,
            deexcitations=computed_data.results.excited_states.et_deexcitations[log_idx],
            indices=selected_indices)
    except MemoryError :
        messages.warning(f"not enough memory for the electron density differences (grid step {step} "
                         "bohr): no EDD, Lambda, d_CT and q_CT. Run the report on a node with more "
                         "memory.")
        mark(computed_data, "excited_states", "unavailable", f"not enough memory (grid step {step} bohr)",
             computed_data.metadata.log_files[log_idx])
        et_transitions = []
    
    computed_data.derived.excited_states.ES_densities[log_idx] = ES_densities
    computed_data.derived.excited_states.grid_X[log_idx] = grid_X
    computed_data.derived.excited_states.grid_Y[log_idx] = grid_Y
    computed_data.derived.excited_states.grid_Z[log_idx] = grid_Z
    
    if (len(et_transitions)> 0):
    
        computed_data.derived.excited_states.Tozer_lambda[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.d_ct[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.q_ct[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.transition_dipoles[log_idx] = [None] * len(et_transitions)
        
        for k in selected_indices:
            if ES_densities is None or ES_densities[k] is None:
                continue
            
            # Transition density and dipole (charge density, phase of the log's dipole)
            eldip = et_eldips_raw[k] if et_eldips_raw is not None and k < len(et_eldips_raw) else None
            magdip = (et_magdips_raw[k] if et_magdips_raw is not None and k < len(et_magdips_raw)
                      and computed_data.derived.excited_states.chiroptical[log_idx] else None)
            tdm = transition_dipole(ES_densities[k], eldip, et_sym[k], et_transitions[k], magdip)
            es = computed_data.results.excited_states
            add_dissymmetry(tdm, es.et_rot[log_idx], k,
                            computed_data.derived.excited_states.rotatory_strengths_velocity[log_idx],
                            es.et_veldips[log_idx], es.et_energies[log_idx])
            computed_data.derived.excited_states.transition_dipoles[log_idx][k] = tdm

            # The picture of the dipole arrows of each state (img-log<k>-DIP-<state>, ground state dipole,
            # transition dipole and charge-transfer arrow) was removed on 06/12/2026 (Thomas Cauchy's
            # decision, review finding of step 9): no report showed it, the transition dipole is in the
            # TDIP picture, and the charge transfer is given by d_CT and q_CT in the table.
            # The velocity-gauge transition dipoles are not drawn; they give R(velocity)
            # (rotatory_strengths_velocity). The magnetic one is drawn through transition_dipole.

            
            # Extract the calculated values of the tozer_lambda, d_CT, Q_CT
            computed_data.derived.excited_states.Tozer_lambda[log_idx][k] = ES_densities[k].lambda_index
            computed_data.derived.excited_states.d_ct[log_idx][k] = ES_densities[k].d_ct_pm
            computed_data.derived.excited_states.q_ct[log_idx][k] = ES_densities[k].q_ct
            
            # TODO : TO CHECK : NOT USED FOR NOW
            # # Extract calculated values of Mu_CT and e- barycenter and hole barycenter
            # computed_data.derived.excited_states.mu_ct[log_idx][k] = ES_densities[k].mu_ct_debye
            # computed_data.derived.excited_states.e_barycenter[log_idx][k] = ES_densities[k].electron_barycentre.tolist()
            # computed_data.derived.excited_states.hole_barycenter[log_idx][k] = ES_densities[k].hole_barycentre.tolist()
            
    messages.info("Computing Excited States Transitions and EDD done")


def compute_nto_states(computed_data: ComputedData, log: LogData, ref_data: Optional[LogData], log_idx: int, config: Config,
                       refused: Optional[str] = None) -> None:
    """Natural transition orbital pairs of the selected states of one TD model.

    Only the NTO coefficients are built here (data_enrichment.nto); their grids are
    computed one pair at a time when the pictures are drawn. They use the orbitals of the TD
    log itself (_td_orbitals): the amplitudes refer to them, signs and order included.

    Parameters
    ----------
    computed_data : ComputedData
    log : LogData
        TD model.
    ref_data : LogData or None
        Model whose orbitals are used: log itself (_td_orbitals), or None with refused.
    log_idx : int
    config : Config
    refused : str, optional
        Why the TD log has no orbitals of its amplitudes (_td_orbitals); ref_data is then None.
    """
    name = log.metadata.log_file
    # Only the orbitals of the TD itself (_td_orbitals, strict rule of 22/12/2026): until then those of the reference
    # were used after a check of atoms, charge, multiplicity, geometry, functional, basis set, HOMO and orbital energies,
    # which cannot see a change of sign or a swap of degenerate orbitals (studies/2026-12-21-orbital-phases)
    if refused:
        mark(computed_data, "nto", "unavailable", refused, name)
        return
    ref_wf = ref_data.results.wavefunction
    if not ref_wf.homo_indexes:
        messages.warning(f"NTO skipped for {name}: no HOMO index in the TD log.")
        mark(computed_data, "nto", "unavailable", "no HOMO index in the TD log", name)
        return
    transitions = log.results.excited_states.et_transitions
    if not transitions:
        messages.warning(f"NTO skipped for {name}: no excitation amplitudes were parsed.")
        mark(computed_data, "nto", "unavailable", "no excitation amplitudes in the log", name)
        return
    # Same state selection as the transitions/EDD so that both sections cover the same states
    selection = config.output.include.excited_states.selection
    indices = [i for i in select_excited_states_indices(computed_data, log_idx,
                                                        selection_mode=selection.mode,
                                                        n=selection.first_n, selection=selection)
               if i < len(transitions)]
    options = config.output.include.excited_states.natural_transition_orbitals
    states = []
    for i in indices:
        try:
            deexcitations = log.results.excited_states.et_deexcitations
            pairs, norm = build_nto_pairs(transitions[i], ref_wf.MO_coefs, ref_wf.homo_indexes,
                                          options.max_pairs, options.min_weight,
                                          deexcitations[i] if deexcitations and i < len(deexcitations) else ())
            complete = norm is not None and norm >= X_NORM_COMPLETE_THRESHOLD
            states.append(NTOState(state=i + 1, pairs=pairs, x_norm=norm, n_amplitudes=len(transitions[i]),
                                   complete=complete))
            if not complete:
                messages.warning(f"NTO for {name}, state {i + 1}: printed amplitudes are incomplete "
                      f"(sum X^2 - sum Y^2 = {norm:.3f} < {X_NORM_COMPLETE_THRESHOLD}); weights and shapes are "
                      "approximate.")
                mark(computed_data, "nto", "approximate", f"state {i + 1}: printed amplitudes incomplete "
                     f"(sum of the squared X minus that of the Y {norm:.3f}, below {X_NORM_COMPLETE_THRESHOLD})", name)
        except (ValueError, IndexError, TypeError) as exc:
            messages.warning(f"NTO skipped for {name}, state {i + 1}: {exc}")
            mark(computed_data, "nto", "unavailable", f"state {i + 1}: {exc}", name)
    computed_data.derived.excited_states.nto_pairs[log_idx] = states
    computed_data.derived.excited_states.nto_references[log_idx] = ref_data


def compute_excited_states(computed_data: ComputedData, list_data_models: List[LogData], ref_data: Optional[LogData],
                           config: Config, compute_flags: ComputeFlags, step: float, settings: Settings) -> None:
    
    """Spectra, transitions, density differences and NTO of every TD model (type td).

    Parameters
    ----------
    computed_data : ComputedData
    list_data_models : list of LogData
    ref_data : LogData or None
        Model whose orbitals the ground-state pictures use (conformity.select_reference_data); None when no log has them.
    config : Config
    compute_flags : ComputeFlags
    step : float
        Grid step (bohr).
    settings : Settings
        Settings of the report: nproc, spectrum range.
    """
    do_abso = compute_flags.compute_ES_absorption_spectrum
    do_CD = compute_flags.compute_ES_CD_spectrum
    do_transitions_and_EDD = compute_flags.compute_ES_transitions_and_EDD
    do_nto = compute_flags.compute_ES_NTO
    
    # Skip if no output enabled
    if (
        do_abso == False
        and do_CD == False
        and do_transitions_and_EDD == False
        and do_nto == False
    ):
        return
    
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing Excited States")
    messages.info("=================================================================")
    
    # The reference model (opt or freq of the ground state): a TD uses its own orbitals when it has them at its geometry,
    # no others (_td_orbitals)
    ref_idx = computed_data.metadata.ref_log_file_idx
    reference = list_data_models[ref_idx] if ref_idx is not None and 0 <= ref_idx < len(list_data_models) else None

    for log_idx,log in enumerate(list_data_models):
        log_file = log.metadata.log_file
        jobs = log.comp_details.general.job_type
        
        if 'td' not in jobs:
            continue

        orbitals, refused = (_td_orbitals(log, reference if reference is not None else ref_data)
                             if (do_nto or do_transitions_and_EDD) else (None, None))
        if refused:
            messages.warning(f"{log_file}: no EDD, transition density, NTO, Lambda, d_CT or q_CT: {refused}.")

        if do_nto:
            compute_nto_states(computed_data, log, orbitals, log_idx, config, refused)
        
        # External iteration (F-SCI-6, part D): the excitation energies of the log are those of its last cycle, in the solvent
        # polarized by one state, not an absorption spectrum; its absorption is a row of the relaxed-states table
        if (do_abso or do_CD) and (log.comp_details.excited_states.state_specific or {}).get("method") == "external iteration":
            reason = "excitation energies of the last cycle of an external iteration (solvent polarized by one state)"
            messages.note(f"{log_file}: {reason}: no absorption or CD spectrum.")
            for section, asked in (("absorption_spectrum", do_abso), ("cd_spectrum", do_CD)):
                if asked:
                    mark(computed_data, section, "unavailable", reason, computed_data.metadata.log_files[log_idx])
        elif (do_abso or do_CD):
            messages.info("\n-----------------------------------------------------------------")
            messages.info(" Compute : Computing Excited States : Absorption and CD Spectrum")
            messages.info(f" (Source : {log_file})")
            messages.info("-----------------------------------------------------------------")
            
            compute_ES_absorption_and_CD_spectrum(computed_data, log_idx, do_abso, do_CD, settings.spectra.range_cm)
        
        if (do_transitions_and_EDD):
            messages.info("\n-----------------------------------------------------------------")
            messages.info(" Compute : Computing Excited States : Transition and EDD")
            messages.info(f" (Source : {log_file})")
            messages.info("-----------------------------------------------------------------")
            
            compute_ES_transitions_and_EDD(computed_data, orbitals, config, log_idx, step, settings.nproc,
                                           refused=refused)


def _td_orbitals(log: LogData, reference: Optional[LogData]) -> Tuple[Optional[LogData], Optional[str]]:
    """Orbitals of the excitation amplitudes of a TD model, for its density differences, transition densities, Lambda,
    d_CT, q_CT and NTO: those printed in the TD log itself, at the geometry of the reference; otherwise none.

    The amplitudes refer to the orbitals of the TD calculation, signs and order included: the density difference, the
    transition density and the NTO change when an orbital changes sign, or when two degenerate orbitals are swapped or
    combined otherwise, and the amplitudes do not; Lambda, which does not depend on the signs, does on the shapes of
    degenerate orbitals.

    Why (Thomas Cauchy, 22/12/2026, strict rule; studies/2026-12-21-orbital-phases): until then a TD log without its
    orbitals used those of the log of the ground-state pictures, whose signs and order need not be those of the TD. ORCA
    redoes the SCF of a TD even from the .gbw of the optimization (44 of the 86 orbitals of acetone change sign: density
    differences off by up to 0.38, transition densities by up to 1.24, relative norms); a Gaussian TD of acetone
    without guess=read changes the sign of 3 of its 72 orbitals (transition density of S10 off by 0.30); with guess=read
    Gaussian still swaps the degenerate pi_g orbitals 8 and 9 of O2 (tests/data/gaussian/o2, OPT.log lines 2092-2102
    against TD.log lines 803-813: Lambda off by up to 0.32, transition densities by 1.3 to 1.7), and the log names the
    checkpoint file it read, not the calculation that wrote it. Each rule that kept a part of the borrowing (with
    guess=read; Lambda alone, with a guard on degenerate orbitals and on unknown orbital energies) was found wrong in a
    new case by three Codex reviews (21-22/12/2026); printing the orbitals in the TD is one keyword. A TD with its own
    orbitals uses them even when no log has the orbitals of the ground-state pictures (Codex review of
    5ac4272..e7f01e4, finding N3: it was refused then).

    Parameters
    ----------
    log : LogData
        TD model.
    reference : LogData or None
        Model whose atoms the pictures are drawn with: the reference (opt or freq of the ground state), or the model of
        the ground-state pictures when there is no reference model; None when there is neither.

    Returns
    -------
    orbitals : LogData or None
        log when it has its orbitals at the geometry of reference; None otherwise.
    refused : str or None
        Why orbitals is None (for the warning and the section status); None when orbitals is log.
    """
    general = log.comp_details.general
    advice = ("add pop=full gfprint to the TD" if general.package == "gaussian"
              else "add Print[ P_Basis ] 2 and Print[ P_MOs ] 1 to the TD" if general.package == "orca"
              else "print the orbitals in the TD calculation")
    if not (_has_orbitals(log) and getattr(log.metadata, "discretizable", False)):
        return None, (f"no orbitals in the TD log: its amplitudes refer to the orbitals of the TD calculation, whose "
                      f"signs and order those of another log need not share; {advice}")
    if reference is None or log is reference or same_geometry(reference, log):
        messages.info(f"EDD and NTO from the orbitals of {log.metadata.log_file}.")
        return log, None
    return None, (f"the orbitals of the TD log are not at the geometry of {reference.metadata.log_file}, whose atoms "
                  "the pictures are drawn with")


def _has_orbitals(model: LogData):
    """Whether a model has what the grids need: MO coefficients, basis set and AO names."""
    general = model.comp_details.general
    mo_coefs = model.results.wavefunction.MO_coefs
    return (mo_coefs is not None and len(mo_coefs) in (1, 2)
            and general.basis_set is not None and general.ao_names is not None)
