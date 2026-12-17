"""Energies of the relaxed (optimized) excited states: adiabatic, 0-0, vertical transitions, Stokes shift (audit finding
F-SCI-6, plan approved by Thomas Cauchy on 17/12/2026).

These are the quantities an experiment is compared with. The logs hold them, and until 17/12/2026 the report gave only the
total energies to subtract by hand. With R_S0 the geometry of the ground state and R_Sn that of the optimized state n:

    vertical absorption  E_Sn(R_S0) - E_S0(R_S0)     excitation energy of state n in a TD log at R_S0
    adiabatic            E_Sn(R_Sn) - E_S0(R_S0)     optimized_state_energy of the opt_es log, minus the reference
    0-0                  adiabatic + ZPE_Sn(R_Sn) - ZPE_S0(R_S0)     harmonic zero-point energies, not scaled
    vertical emission    E_Sn(R_Sn) - E_S0(R_Sn)     excitation energy of state n in the opt_es log
    Stokes shift         vertical absorption - vertical emission
    fluorescence rate    k_r = RADIATIVE_RATE_PER_F_CM1_SQUARED f nu^2, f and nu of the vertical emission; radiative lifetime 1 / k_r

What is not given, and why (a value that mixes calculations is worse than none):

- nothing relative to R_S0 when no ground-state log is an optimization: E_S0(R_S0) is then not a minimum at this level;
- no vertical absorption nor Stokes shift from a TD log of the other method (full TD-DFT and TDA: tests/data/gaussian/o2);
- a Stokes shift for the excited singlets of a closed-shell molecule only: the absorption S0 -> T1 is not observed;
- no 0-0 energy without the frequencies of both states, or with an imaginary one: the S1 of planar formaldehyde is a saddle
  point (560i cm-1 in tests/data), and the zero-point energy leaves this mode out;
- frequencies of the excited state at another geometry than its optimization are not used, with a warning.

The fluorescence rate is the Einstein coefficient of the phosphorescence (optimized_excited_states.compute_phosphorescence;
Strickler and Berg 1962, eq. 1, narrow band, refractive index 1), given for the same states as the Stokes shift: for a triplet f
is 0 without spin-orbit coupling. Gaussian prints f with 4 decimals, which limits the rate of a weak transition (acetone S1, f =
0.0007: 7 %): the report shows two significant digits. No non-radiative rate, hence no quantum yield nor measured lifetime.

State n keeps its label (S1, T1...) at both geometries; its character may change between them (state crossing), which
nothing here detects.
"""
from typing import Optional

from quchemreport.config.config import Config
from quchemreport.quality_check_engine.conformity import same_nre
from quchemreport.utility_services import messages
from quchemreport.utility_services.computed_data import ComputedData, RelaxedState
from quchemreport.utility_services.naming import emitting_state_index, spin_letter, state_caption
from quchemreport.utility_services.units import EV_PER_HARTREE, RADIATIVE_RATE_PER_F_CM1_SQUARED, ev_from_cm1_cclib

# Two logs of the same state at the same geometry have the same energy: the excitation energies are printed with 4 decimals
# in eV (1.8e-6 hartree) and the SCF is converged to about 1e-8; OPT_ES1 and FREQ_ES1 of h2co are within 1e-6 hartree
SAME_ENERGY = 1e-5


def _jobs(computed_data: ComputedData, i: int) -> list[str]:
    return computed_data.comp_details.general.job_type[i] or []


def _is_excited(computed_data: ComputedData, i: int) -> bool:
    return any("_es" in job for job in _jobs(computed_data, i))


def _imaginary(computed_data: ComputedData, i: int) -> list[float]:
    return [f for f in computed_data.results.freq.vibrational_freq[i] or [] if f is not None and f < 0]


def _imaginary_reason(computed_data: ComputedData, i: int, state: str) -> Optional[str]:
    frequencies = _imaginary(computed_data, i)
    if not frequencies:
        return None
    values = ", ".join(f"{abs(f):.0f}i" for f in frequencies)
    return f"{state} has an imaginary frequency ({values} cm-1): its geometry is not a minimum"


def _same_point(computed_data: ComputedData, i: int, j: int) -> bool:
    """Whether two logs of an excited state are at the same geometry, with the same energy."""
    nre = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz
    energies = computed_data.results.wavefunction.optimized_state_energy
    return same_nre(nre[i], nre[j]) and abs(energies[i] - energies[j]) < SAME_ENERGY


def _vertical_absorption(computed_data: ComputedData, label: str, method: Optional[str],
                         solvent: Optional[str]) -> tuple[Optional[float], Optional[str], Optional[str]]:
    """(energy in cm-1, log file, None) of the state in the first TD log at the ground-state geometry with the
    same method and medium, or (None, None, reason)."""
    es, other = computed_data.results.excited_states, None
    for i, log_file in enumerate(computed_data.metadata.log_files):
        symmetries = es.et_sym[i]
        if _is_excited(computed_data, i) or not symmetries or not es.et_energies[i]:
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
            return es.et_energies[i][k], log_file, None
    return None, None, other or f"no excited-state calculation with {label} at the ground-state geometry"


def _ground_state_zpe(computed_data: ComputedData, solvent: Optional[str]) -> tuple[Optional[float], Optional[str]]:
    """(zero-point energy of the ground state in hartree, None) or (None, reason)."""
    reason = "no frequencies of the ground state"
    for i, zpe in enumerate(computed_data.results.freq.zero_point_energy):
        if zpe is None or _is_excited(computed_data, i) or computed_data.comp_details.general.solvent[i] != solvent:
            continue
        reason = _imaginary_reason(computed_data, i, "the ground state")
        if reason is None:
            return zpe, None
    return None, reason


def _relaxed_state(computed_data: ComputedData, group: list[int], label: str, state_index: int) -> RelaxedState:
    """Energies of one optimized state, from the logs of its group (same state, same geometry)."""
    wavefunction, general = computed_data.results.wavefunction, computed_data.comp_details.general
    i = next((i for i in group if "opt_es" in _jobs(computed_data, i)), group[0])
    ref = computed_data.metadata.ref_log_file_idx
    solvent, method = general.solvent[i], computed_data.comp_details.excited_states.method[i]
    state = RelaxedState(state=label, log_file=computed_data.metadata.log_files[i], method=method, solvent=solvent,
                         vertical_emission=float(ev_from_cm1_cclib(computed_data.results.excited_states.et_energies[i][state_index])))

    optimized = any("opt" in _jobs(computed_data, j) for j in range(len(general.job_type)))
    if not optimized:
        state.reasons["adiabatic"] = "no optimization of the ground state among the log files"
    elif wavefunction.total_energy_method[ref] != "SCF" or wavefunction.total_molecular_energy[ref] is None:
        state.reasons["adiabatic"] = "the energy of the reference is not an SCF energy"
    elif general.solvent[ref] != solvent:
        state.reasons["adiabatic"] = "the reference is in another medium"
    else:
        state.adiabatic = (wavefunction.optimized_state_energy[i] - wavefunction.total_molecular_energy[ref]) * EV_PER_HARTREE

    energy, log_file, reason = _vertical_absorption(computed_data, label, method, solvent)
    if reason is None:
        state.vertical_absorption, state.absorption_log_file = float(ev_from_cm1_cclib(energy)), log_file
    else:
        state.reasons["vertical_absorption"] = reason
    es = computed_data.results.excited_states
    spin_allowed = computed_data.molecule.multiplicity[ref] == 1 and spin_letter(es.et_sym[i][state_index]) == "S"
    if spin_allowed and state.vertical_absorption is not None:
        state.stokes_shift = state.vertical_absorption - state.vertical_emission
    if spin_allowed:
        fosc = es.et_oscs[i][state_index] if es.et_oscs[i] else None
        if fosc:
            state.k_r = float(RADIATIVE_RATE_PER_F_CM1_SQUARED * fosc * es.et_energies[i][state_index] ** 2)
            state.lifetime = 1.0 / state.k_r
        else:
            state.reasons["k_r"] = ("the log gives no oscillator strength" if fosc is None
                                    else "the oscillator strength of the emission is printed as zero")

    if state.adiabatic is None:
        state.reasons["zero_zero"] = state.reasons["adiabatic"]
        return state
    zpe_ground, reason = _ground_state_zpe(computed_data, solvent)
    with_zpe = next((j for j in group if computed_data.results.freq.zero_point_energy[j] is not None), None)
    if reason is None and with_zpe is None:
        reason = f"no frequencies of {label} at this geometry"
    if reason is None:
        reason = _imaginary_reason(computed_data, with_zpe, label)
    if reason is None:
        state.zero_zero = state.adiabatic + (computed_data.results.freq.zero_point_energy[with_zpe] - zpe_ground) * EV_PER_HARTREE
    else:
        state.reasons["zero_zero"] = reason
    return state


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
    derived, groups = computed_data.derived.optimized_excited_states, []
    derived.relaxed_states, derived.s1_t1_gap = [], None
    for i, log_file in enumerate(computed_data.metadata.log_files):
        if (not _is_excited(computed_data, i)
                or computed_data.results.wavefunction.optimized_state_energy[i] is None):     # said once before
            continue
        symmetries = computed_data.results.excited_states.et_sym[i]
        index = emitting_state_index(config.logfiles[config_indexes[i]].excited_state_number, len(symmetries or []))
        if index is None:
            continue
        label = state_caption(symmetries, index)
        same_state = [g for g in groups if g[1] == label]
        group = next((g for g in same_state if _same_point(computed_data, g[0][0], i)), None)
        if group is not None:
            group[0].append(i)
            continue
        if same_state:
            messages.warning(f"{log_file} and {computed_data.metadata.log_files[same_state[0][0][0]]} describe {label} at two "
                             "geometries: their energies and frequencies are not combined.")
        groups.append(([i], label, index))
    derived.relaxed_states = [_relaxed_state(computed_data, *group) for group in groups]
    derived.s1_t1_gap = _s1_t1_gap(derived.relaxed_states)


def _s1_t1_gap(states: list[RelaxedState]) -> Optional[float]:
    """Adiabatic energy of S1 minus that of T1 (eV), each at its own geometry; None unless each is optimized once, with
    the same method and in the same medium."""
    found = []
    for label in ("S1", "T1"):
        same = [s for s in states if s.state == label and s.adiabatic is not None]
        if len(same) != 1:
            return None
        found += same
    singlet, triplet = found
    if singlet.method != triplet.method or singlet.solvent != triplet.solvent:
        return None
    return singlet.adiabatic - triplet.adiabatic
