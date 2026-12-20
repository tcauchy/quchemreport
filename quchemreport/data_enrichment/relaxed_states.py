"""Energies of the relaxed (optimized) excited states: adiabatic, 0-0, vertical transitions, Stokes shift (audit finding
F-SCI-6, plan approved by Thomas Cauchy on 17/12/2026).

These are the quantities an experiment is compared with. The logs hold them, and until 17/12/2026 the report gave only the
total energies to subtract by hand. With R_S0 the geometry of the ground state and R_Sn that of the optimized state n:

    vertical absorption  E_Sn(R_S0) - E_S0(R_S0)     excitation energy of state n in a TD log at R_S0
    adiabatic            E_Sn(R_Sn) - E_S0(R_S0)     optimized_state_energy of the opt_es log, minus the reference
    0-0                  adiabatic + ZPE_Sn(R_Sn) - ZPE_S0(R_S0)     harmonic zero-point energies of the logs, with the
                                                                 frequency scale factor of each (1 when not scaled)
    vertical emission    E_Sn(R_Sn) - E_S0(R_Sn)     excitation energy of state n in the opt_es log
    Stokes shift         vertical absorption - vertical emission
    fluorescence rate    k_r = RADIATIVE_RATE_PER_F_CM1_SQUARED f nu^2, f and nu of the vertical emission; radiative lifetime 1 / k_r

What is not given, and why (a value that mixes calculations is worse than none):

- no adiabatic nor 0-0 energy when no ground-state log is an optimization: E_S0(R_S0) is then not a minimum at this
  level (the vertical absorption, the Stokes shift and the rates do not use it and are still given; open point of
  docs/decisions/2026-12-20-reference-roles.md);
- no vertical absorption nor Stokes shift from a TD log of the other method (full TD-DFT and TDA: tests/data/gaussian/o2);
- a Stokes shift for the excited singlets of a closed-shell molecule only: the absorption S0 -> T1 is not observed;
- no 0-0 energy without the frequencies of both states, or with an imaginary one: the S1 of planar formaldehyde is a saddle
  point (560i cm-1 in tests/data), and the zero-point energy leaves this mode out;
- no 0-0 energy from two frequency logs scaled by different factors by the programs (_scale_factor_reason);
- frequencies of the excited state at another geometry than its optimization are not used, with a warning.

The fluorescence rate is the Einstein coefficient of the phosphorescence (optimized_excited_states.compute_phosphorescence;
Strickler and Berg 1962, eq. 1, narrow band, refractive index 1), given for the same states as the Stokes shift: for a triplet f
is 0 without spin-orbit coupling. Gaussian prints f with 4 decimals, which limits the rate of a weak transition (acetone S1, f =
0.0007: 7 %): the report shows two significant digits. No non-radiative rate, hence no quantum yield nor measured lifetime.

In an implicit solvent (F-SCI-6, part D, 17/12/2026), a vertical transition is faster than the reorientation of the solvent:
its energy is computed out of equilibrium, while the geometries, the frequencies, the adiabatic and 0-0 energies are in
equilibrium (Jacquemin, Duchemin, Blase, J. Chem. Theory Comput. 2015, 11, 5340, doi:10.1021/acs.jctc.5b00619, section 2).
Gaussian and ORCA follow this for their defaults, so that an opt_es log gives the emission in equilibrium and a td log the
absorption out of equilibrium. Measured on S1 of trans-butadiene in water: the emission of the opt_es log is 0.41 eV (Gaussian
09) and 0.60 eV (ORCA 6.1 and 7.0) below the single point out of equilibrium at the same geometry. Hence the type td_es, a TD
single point at the geometry of the opt_es log, which gives the vertical emission in a solvent; the regime of each energy is
the one printed in its log, and two regimes are never subtracted.

These energies come from the linear response: the solvent responds to the transition density. The state-specific schemes of
Gaussian let it respond to the density of the state (step 2 of part D): corrected linear response (cLR, SCRF=CorrectedLR or
PisaLR) and external iteration (SCRF=ExternalIteration). Each gives a total energy of the state, printed in its own line, and
makes its own row, never mixed with another scheme:

    vertical absorption  E_Sn(R_S0), non-equilibrium - E_S0(R_S0)        td log with the scheme, minus the reference
    adiabatic            E_Sn(R_Sn), equilibrium - E_S0(R_S0)            td_es log with the scheme, minus the reference
    vertical emission    E_Sn(R_Sn), equilibrium - E_S0(R_Sn), in the solvent frozen by the state: sp_es log (NonEq=Read)

The cycle is that of the Gaussian documentation (gaussian.com/scrf, acetaldehyde), whose energies are the expected values of
tests/test_relaxed_states.py. No fluorescence rate in these rows: the oscillator strength is that of the linear response.

State n keeps its label (S1, T1...) at both geometries; its character may change between them (state crossing), which
nothing here detects.
"""
from typing import Optional

from quchemreport.config.config import Config
from quchemreport.data_enrichment.reference_roles import (by_priority, choose, energy_zero, ground_multiplicity,
                                                          ground_state_candidates)
from quchemreport.quality_check_engine.conformity import same_nre
from quchemreport.utility_services import messages
from quchemreport.utility_services.computed_data import ComputedData, RelaxedState
from quchemreport.utility_services.log_data import EXCITED_GEOMETRY_TYPES, GAS_PHASE
from quchemreport.utility_services.naming import emitting_state_index, spin_letter, state_caption
from quchemreport.utility_services.units import EV_PER_HARTREE, RADIATIVE_RATE_PER_F_CM1_SQUARED, ev_from_cm1_cclib

# Two logs of the same state at the same geometry have the same energy: the excitation energies are printed with 4 decimals
# in eV (1.8e-6 hartree) and the SCF is converged to about 1e-8; OPT_ES1 and FREQ_ES1 of h2co are within 1e-6 hartree
SAME_ENERGY = 1e-5
EQUILIBRIUM, NON_EQUILIBRIUM = "equilibrium", "non-equilibrium"
LINEAR_RESPONSE, EXTERNAL_ITERATION = "linear response", "external iteration"


def _jobs(computed_data: ComputedData, i: int) -> list[str]:
    return computed_data.comp_details.general.job_type[i] or []


def _is_excited(computed_data: ComputedData, i: int) -> bool:
    return bool(EXCITED_GEOMETRY_TYPES & set(_jobs(computed_data, i)))


def _is_optimization(computed_data: ComputedData, i: int) -> bool:
    """Optimization or frequencies of the excited state (not a single point at its geometry)."""
    return bool({"opt_es", "freq_es"} & set(_jobs(computed_data, i)))


def _solvated(computed_data: ComputedData, i: int) -> bool:
    return computed_data.comp_details.general.solvent[i] != GAS_PHASE


def _regime(computed_data: ComputedData, i: int) -> Optional[str]:
    return computed_data.comp_details.excited_states.solvation[i]


def _scheme(computed_data: ComputedData, i: int) -> Optional[str]:
    """State-specific scheme of a log ("cLR", "external iteration"), None for the linear response alone."""
    return (computed_data.comp_details.excited_states.state_specific[i] or {}).get("method")


def _imaginary(computed_data: ComputedData, i: int) -> list[float]:
    return [f for f in computed_data.results.freq.vibrational_freq[i] or [] if f is not None and f < 0]


def _imaginary_reason(computed_data: ComputedData, i: int, state: str) -> Optional[str]:
    frequencies = _imaginary(computed_data, i)
    if not frequencies:
        return None
    values = ", ".join(f"{abs(f):.0f}i" for f in frequencies)
    return f"{state} has an imaginary frequency ({values} cm-1): its geometry is not a minimum"


def _same_point(computed_data: ComputedData, i: int, j: int) -> bool:
    """Whether two logs of an excited state are at the same geometry, with the same energy when both are optimizations or
    frequencies (the energy of a single point depends on the regime of its solvent)."""
    nre = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz
    if not same_nre(nre[i], nre[j]):
        return False
    energies = computed_data.results.wavefunction.optimized_state_energy
    return (not (_is_optimization(computed_data, i) and _is_optimization(computed_data, j))
            or abs(energies[i] - energies[j]) < SAME_ENERGY)


def _vertical_absorption(computed_data: ComputedData, label: str, method: Optional[str], solvent: Optional[str],
                         regime: Optional[str]) -> tuple[Optional[int], Optional[int], Optional[str]]:
    """(log index, state index, None) of the TD log at the ground-state geometry with this state, the same method and the
    same medium, or (None, None, reason): the first one in the regime of the emission, else the first one."""
    found, other = [], None
    es = computed_data.results.excited_states
    for i, log_file in enumerate(computed_data.metadata.log_files):
        symmetries = es.et_sym[i]
        if (_is_excited(computed_data, i) or not symmetries or not es.et_energies[i]
                or _scheme(computed_data, i) == EXTERNAL_ITERATION):      # excitation energy of the last cycle
            continue
        k = next((k for k in range(len(symmetries)) if state_caption(symmetries, k) == label), None)
        if k is None:
            continue
        td_method = computed_data.comp_details.excited_states.method[i]
        if method and td_method and td_method != method:
            other = other or f"{log_file} is a {td_method} calculation, the optimization is {method}"
        elif computed_data.comp_details.general.solvent[i] != solvent:
            other = other or f"{log_file} is in another medium"
        else:
            found.append((i, k))
    if not found:
        return None, None, other or f"no excited-state calculation with {label} at the ground-state geometry"
    i, k = next(((i, k) for i, k in found if _regime(computed_data, i) == regime), found[0])
    return i, k, None


def _ground_state_minima(computed_data: ComputedData, solvent: Optional[str]) -> tuple[list[int], Optional[str]]:
    """(ground-state candidates with a zero-point energy in this medium and no imaginary frequency, None), or ([], reason)."""
    zpe = computed_data.results.freq.zero_point_energy
    with_zpe = [i for i in ground_state_candidates(computed_data)
                if zpe[i] is not None and computed_data.comp_details.general.solvent[i] == solvent]
    if not with_zpe:
        return [], "no frequencies of the ground state"
    minima = [i for i in with_zpe if not _imaginary(computed_data, i)]
    return (minima, None) if minima else ([], _imaginary_reason(computed_data, with_zpe[0], "the ground state"))


def _ground_state_zpe(computed_data: ComputedData, config_indexes: list[int], minima: list[int], factor: Optional[float],
                      label: str) -> tuple[Optional[int], Optional[str]]:
    """(index of the log with the zero-point energy of the ground state, None) or (None, reason): among the minima, those
    computed with the frequency scale factor of the excited state, chosen by reference_roles.choose (role Z).

    Why (Codex audit of 20/12/2026, finding B1; decisions D2 and D3 of docs/decisions/2026-12-20-reference-roles.md): until
    20/12/2026 the first log of the YAML file with a zero-point energy was taken before its scale factor was compared. Acetone,
    Gaussian 09 PBE0/6-31G(d), tests/data gaussian/acetone: OPT, FREQ_scaled097, FREQ, OPT_ES1, FREQ_ES1 gave no 0-0 energy
    (FREQ_scaled097, 0.97, against FREQ_ES1, 1), and FREQ before FREQ_scaled097 gave 3.905 eV: the same files, two results.
    Any log of the ground state, charge and multiplicity of the reference, was taken (an ion with frequencies too).
    """
    factors = computed_data.comp_details.freq.thermochemistry_frequency_scale_factor
    same_factor = [i for i in minima if factors[i] == factor]
    if not same_factor:
        best = by_priority(computed_data, config_indexes, minima)[0]
        return None, _scale_factor_reason(factors[best], factor, label)
    zpe = computed_data.results.freq.zero_point_energy
    return choose(computed_data, config_indexes, same_factor, lambda i: zpe[i], "zero-point energy of the ground state")


def _scale_factor_reason(ground: Optional[float], excited: Optional[float], label: str) -> Optional[str]:
    """Why two zero-point energies cannot be subtracted for their frequency scale factors, None when they can (F-SCI-5 step 3,
    rule approved by Thomas Cauchy on 19/12/2026).

    Why: the scale factor multiplies every frequency, hence the zero-point energy. Acetone, Gaussian 09 PBE0/6-31G(d): the
    ground state scaled by 0.97 (tests/data gaussian/acetone/FREQ_scaled097) and S1 unscaled (FREQ_ES1) gave a 0-0 energy 0.069
    eV too high (3.974 instead of 3.905 eV), without any message. Equal factors, both 1 or both the same factor, give the 0-0
    energy; when neither log prints a factor (ORCA before 4.1) they cannot be compared and the 0-0 energy is given, the caption
    then saying "not printed"; when only one prints it, the two cannot be checked to be the same and the 0-0 energy is not given.
    """
    if ground == excited:
        return None
    if ground is None or excited is None:
        missing, other, value = ("the ground state", label, excited) if ground is None else (label, "the ground state", ground)
        return (f"the frequency scale factor of the zero-point energy of {missing} is not printed by the program, that of "
                f"{other} is {value:g}")
    return (f"the zero-point energies were computed with different frequency scale factors ({ground:g} for the ground state, "
            f"{excited:g} for {label})")


def _zero_zero(computed_data: ComputedData, config_indexes: list[int], group: list[int], state: RelaxedState) -> None:
    """0-0 energy of a state from its adiabatic energy and the frequencies of both states, or the reason of its absence."""
    if state.adiabatic is None:
        state.reasons["zero_zero"] = state.reasons["adiabatic"]
        return
    zpe = computed_data.results.freq.zero_point_energy
    minima, reason = _ground_state_minima(computed_data, state.solvent)
    with_zpe = next((j for j in group if zpe[j] is not None), None)
    if reason is None and with_zpe is None:
        reason = f"no frequencies of {state.state} at this geometry"
    if reason is None:
        reason = _imaginary_reason(computed_data, with_zpe, state.state)
    factors = computed_data.comp_details.freq.thermochemistry_frequency_scale_factor
    if reason is None:
        ground, reason = _ground_state_zpe(computed_data, config_indexes, minima, factors[with_zpe], state.state)
    if reason is None:
        state.zero_zero = state.adiabatic + (zpe[with_zpe] - zpe[ground]) * EV_PER_HARTREE
        # the zero-point energies are those of the programs, scaled when the user asked them to (F-SCI-5, 19/12/2026):
        # the report states the factor of each log
        state.zero_zero_scale_factors = (factors[ground], factors[with_zpe])
        state.ground_state_zpe_log_file = computed_data.metadata.log_files[ground]
    else:
        state.reasons["zero_zero"] = reason


def emission_log(computed_data: ComputedData, group: list[int]) -> int:
    """Log of the group whose vertical emission is used: in a solvent the first single point out of equilibrium (td_es), else
    the optimization, else the first log."""
    if _solvated(computed_data, group[0]):
        single_point = next((i for i in group if not _is_optimization(computed_data, i)
                             and _regime(computed_data, i) == NON_EQUILIBRIUM), None)
        if single_point is not None:
            return single_point
    return next((i for i in group if "opt_es" in _jobs(computed_data, i)), group[0])


def _stokes_shift(computed_data: ComputedData, state: RelaxedState, solvated: bool) -> None:
    """Stokes shift of a state with both vertical energies, when they are in the same regime of the solvent."""
    if solvated and None in (state.absorption_regime, state.emission_regime):
        state.reasons["stokes_shift"] = ("a log does not print the regime of its solvent (terse output of Gaussian, #t), and "
                                         "absorption and emission can only be compared in the same one")
    elif state.absorption_regime != state.emission_regime:
        missing = ("add a TD single point at the geometry of the excited state, type td_es"
                   if state.emission_regime == EQUILIBRIUM else "add a TD single point in this regime")
        state.reasons["stokes_shift"] = (f"the solvent is in {state.absorption_regime} for the absorption and in "
                                         f"{state.emission_regime} for the emission: {missing}")
    else:
        state.stokes_shift = state.vertical_absorption - state.vertical_emission


def _relaxed_state(computed_data: ComputedData, config: Config, config_indexes: list[int], group: list[int],
                   label: str) -> RelaxedState:
    """Energies of one optimized state, from the logs of its group (same state, same geometry)."""
    wavefunction, es = computed_data.results.wavefunction, computed_data.results.excited_states
    details = computed_data.comp_details.excited_states
    i = next((i for i in group if "opt_es" in _jobs(computed_data, i)), group[0])
    e = emission_log(computed_data, group)
    state_index = config.logfiles[config_indexes[e]].excited_state_number - 1
    solvated = _solvated(computed_data, i)
    state = RelaxedState(state=label, log_file=computed_data.metadata.log_files[i], method=details.method[i],
                         solvent=computed_data.comp_details.general.solvent[i],
                         solvent_model=LINEAR_RESPONSE if solvated else None,
                         emission_log_file=computed_data.metadata.log_files[e], emission_regime=_regime(computed_data, e),
                         vertical_emission=float(ev_from_cm1_cclib(es.et_energies[e][state_index])))

    zero, reason = energy_zero(computed_data, state.solvent)
    if reason is None and solvated and _regime(computed_data, i) == NON_EQUILIBRIUM:
        reason = f"{state.log_file} is out of equilibrium with the solvent: give the optimization of {label} (opt_es)"
    if reason is None:
        state.adiabatic = (wavefunction.optimized_state_energy[i] - wavefunction.total_molecular_energy[zero]) * EV_PER_HARTREE
        state.ground_state_log_file = computed_data.metadata.log_files[zero]
    else:
        state.reasons["adiabatic"] = reason

    absorption, k, reason = _vertical_absorption(computed_data, label, state.method, state.solvent, state.emission_regime)
    if reason is None:
        state.vertical_absorption = float(ev_from_cm1_cclib(es.et_energies[absorption][k]))
        state.absorption_log_file = computed_data.metadata.log_files[absorption]
        state.absorption_regime = _regime(computed_data, absorption)
    else:
        state.reasons["vertical_absorption"] = reason
    spin_allowed = ground_multiplicity(computed_data) == 1 and spin_letter(es.et_sym[e][state_index]) == "S"
    if spin_allowed and state.vertical_absorption is not None:
        _stokes_shift(computed_data, state, solvated)
    if spin_allowed:
        fosc = es.et_oscs[e][state_index] if es.et_oscs[e] else None
        if fosc:
            state.k_r = float(RADIATIVE_RATE_PER_F_CM1_SQUARED * fosc * es.et_energies[e][state_index] ** 2)
            state.lifetime = 1.0 / state.k_r
        else:
            state.reasons["k_r"] = ("the log gives no oscillator strength" if fosc is None
                                    else "the oscillator strength of the emission is printed as zero")
    _zero_zero(computed_data, config_indexes, group, state)
    return state


def _state_specific_log(computed_data: ComputedData, scheme: str, label: str, regime: str, reference: RelaxedState,
                        nre: Optional[float]) -> Optional[int]:
    """First log with the energy of this state in this scheme and regime, same method and medium as the linear-response row:
    at the geometry of nuclear repulsion energy nre, or at that of the ground state (nre None)."""
    details, general = computed_data.comp_details.excited_states, computed_data.comp_details.general
    for i, data in enumerate(details.state_specific):
        symmetries = computed_data.results.excited_states.et_sym[i]
        if (_scheme(computed_data, i) != scheme or data.get("regime") != regime or data.get("state") is None
                or data.get("total_energy") is None or state_caption(symmetries, data["state"]) != label
                or details.method[i] != reference.method or general.solvent[i] != reference.solvent):
            continue
        geometry = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz[i]
        if (same_nre(geometry, nre) if nre is not None else not _is_excited(computed_data, i)):
            return i
    return None


def _frozen_solvent_ground_state(computed_data: ComputedData, config_indexes: list[int], excited: int,
                                 nre: float) -> tuple[Optional[int], Optional[str]]:
    """(log of the ground state in the solvent frozen by the excited state of log ``excited``, None) or (None, reason).

    The log does not say which state froze the solvent: it is the step of the same file (Link1), else the only such log at
    this geometry when a single scheme is present."""
    general, es = computed_data.comp_details.general, computed_data.results.excited_states
    nres = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz
    at_geometry = [i for i in range(len(nres)) if _is_excited(computed_data, i) and not es.et_energies[i]
                   and same_nre(nres[i], nre) and general.solvent[i] == general.solvent[excited]]
    frozen = [i for i in at_geometry if general.scf_solvation[i] == NON_EQUILIBRIUM]
    if not frozen:
        return None, (f"{computed_data.metadata.log_files[at_geometry[0]]} is in equilibrium with the solvent: NonEq=Read (external "
                      "iteration) or NonEq=Load (cLR) is missing" if at_geometry else "no ground state in the solvent frozen by the excited state (type sp_es)")
    same_file = [i for i in frozen if config_indexes[i] == config_indexes[excited]]
    schemes = {_scheme(computed_data, i) for i in range(len(nres)) if _is_excited(computed_data, i)} - {None}
    if len(same_file) == 1:
        return same_file[0], None
    if len(frozen) == 1 and len(schemes) == 1:
        return frozen[0], None
    return None, ("several calculations with a frozen solvent at this geometry: put the excited state and its ground state in "
                  "one file (Link1)")


def _state_specific_rows(computed_data: ComputedData, config_indexes: list[int], group: list[int],
                         reference: RelaxedState) -> list[RelaxedState]:
    """One RelaxedState per state-specific scheme found for the state of a linear-response row."""
    rows = []
    log_files, details = computed_data.metadata.log_files, computed_data.comp_details.excited_states
    nre = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz[group[0]]
    ground = computed_data.results.wavefunction.total_molecular_energy
    energy = lambda i: details.state_specific[i]["total_energy"]
    for scheme in ("cLR", EXTERNAL_ITERATION):
        absorption = _state_specific_log(computed_data, scheme, reference.state, NON_EQUILIBRIUM, reference, None)
        relaxed = _state_specific_log(computed_data, scheme, reference.state, EQUILIBRIUM, reference, nre)
        if absorption is None and relaxed is None:
            continue
        row = RelaxedState(state=reference.state, log_file=log_files[absorption if relaxed is None else relaxed],
                           method=reference.method, solvent=reference.solvent, solvent_model=scheme)
        zero, no_reference = energy_zero(computed_data, reference.solvent)
        missing = no_reference or f"no calculation with {scheme} out of equilibrium at the ground-state geometry (td)"
        if absorption is None or no_reference:
            row.reasons["vertical_absorption"] = missing
        else:
            row.vertical_absorption = (energy(absorption) - ground[zero]) * EV_PER_HARTREE
            row.absorption_log_file, row.absorption_regime = log_files[absorption], NON_EQUILIBRIUM
        if relaxed is None:
            for key in ("adiabatic", "vertical_emission"):
                row.reasons[key] = f"no calculation with {scheme} in equilibrium at the geometry of {reference.state} (td_es)"
        else:
            if no_reference:
                row.reasons["adiabatic"] = no_reference
            else:
                row.adiabatic = (energy(relaxed) - ground[zero]) * EV_PER_HARTREE
                row.ground_state_log_file = log_files[zero]
            frozen, reason = _frozen_solvent_ground_state(computed_data, config_indexes, relaxed, nre)
            if reason:
                row.reasons["vertical_emission"] = reason
            else:
                row.vertical_emission = (energy(relaxed) - ground[frozen]) * EV_PER_HARTREE
                row.emission_log_file, row.emission_regime = log_files[frozen], NON_EQUILIBRIUM
        if reference.stokes_shift is not None or "stokes_shift" in reference.reasons:        # a spin-allowed transition
            if row.vertical_absorption is not None and row.vertical_emission is not None:
                row.stokes_shift = row.vertical_absorption - row.vertical_emission
        _zero_zero(computed_data, config_indexes, group, row)
        rows.append(row)
    return rows


def relaxed_state_groups(computed_data: ComputedData, config: Config,
                         config_indexes: list[int]) -> list[tuple[list[int], str]]:
    """([log indexes], label) of each optimized state at each of its geometries (_same_point)."""
    groups = []
    for i, _ in enumerate(computed_data.metadata.log_files):
        if (not _is_excited(computed_data, i)
                or computed_data.results.wavefunction.optimized_state_energy[i] is None):     # said once before
            continue
        symmetries = computed_data.results.excited_states.et_sym[i]
        index = emitting_state_index(config.logfiles[config_indexes[i]].excited_state_number, len(symmetries or []))
        if index is None:
            continue
        label = state_caption(symmetries, index)
        group = next((g for g, name in groups if name == label and _same_point(computed_data, g[0], i)), None)
        if group is None:
            groups.append(([i], label))
        else:
            group.append(i)
    return groups


def compute_relaxed_states(computed_data: ComputedData, config: Config, config_indexes: list[int]) -> None:
    """Fill derived.optimized_excited_states.relaxed_states (one RelaxedState per optimized state and geometry) and
    s1_t1_gap, after compute_optimized_state_energies.

    Parameters
    ----------
    computed_data : ComputedData
    config : Config
    config_indexes : list of int
        Entry of the YAML file (config.logfiles) of each model.
    """
    derived, log_files = computed_data.derived.optimized_excited_states, computed_data.metadata.log_files
    groups, first = relaxed_state_groups(computed_data, config, config_indexes), {}
    for group, label in groups:
        if label in first:
            messages.warning(f"{log_files[group[0]]} and {log_files[first[label]]} describe {label} at two "
                             "geometries: their energies and frequencies are not combined.")
        first.setdefault(label, group[0])
    derived.relaxed_states = []
    for group, label in groups:
        row = _relaxed_state(computed_data, config, config_indexes, group, label)
        derived.relaxed_states += [row] + _state_specific_rows(computed_data, config_indexes, group, row)
    derived.s1_t1_gap = _s1_t1_gap(derived.relaxed_states)


def _s1_t1_gap(states: list[RelaxedState]) -> Optional[float]:
    """Adiabatic energy of S1 minus that of T1 (eV), each at its own geometry; None unless each is optimized once, with
    the same method and in the same medium. Linear response in a solvent."""
    found = []
    for label in ("S1", "T1"):
        same = [s for s in states if s.state == label and s.adiabatic is not None
                and s.solvent_model in (None, LINEAR_RESPONSE)]
        if len(same) != 1:
            return None
        found += same
    singlet, triplet = found
    if singlet.method != triplet.method or singlet.solvent != triplet.solvent:
        return None
    return singlet.adiabatic - triplet.adiabatic
