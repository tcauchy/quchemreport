"""The ground-state log used for each role of the reference (design approved by Thomas Cauchy on 20/12/2026,
docs/decisions/2026-12-20-reference-roles.md).

The YAML flag ``reference: true`` marks one log, and until 20/12/2026 that log served most uses of "the
reference" (the zero-point energy of the ground state and the orbitals of the grids could already come from
another log). The uses need different things (Codex audit of 20/12/2026, validation/audit_codex_20261219/AUDIT.md,
findings A1 and B1):

- E, energy zero of the optimized excited states (adiabatic, 0-0, state-specific absorption): a ground-state
  minimum in the medium and at the level of the excited state;
- Z, zero-point energy of the ground state for the 0-0 energy;
- M, spin of the ground state (whether an emission is spin-allowed);
- N, the N-electron system of the ions (reactivity);
- P, the orbitals of the grids (quality_check_engine.conformity.select_reference_data);
- G, the identity and geometry shown (the reference itself).

E and M are asked here (energy_zero, ground_multiplicity; step 1, f58ccf7). The roles choose among the ground-state
candidates (ground_state_candidates) with one rule (choose) and its tolerance (GROUND_STATE_TOLERANCE): Z
(relaxed_states._ground_state_zpe), E (energy_zero) and N (reactivity.n_electron_system) since 20/12/2026. M is the
multiplicity of the reference, which every candidate has. Equivalent candidates of equal kind are still ranked by
their model index, that is the order of the YAML file across files (_priority).
"""
from types import SimpleNamespace
from typing import Callable, Optional, Sequence

from quchemreport.quality_check_engine.conformity import same_nre
from quchemreport.utility_services import messages
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.log_data import EXCITED_GEOMETRY_TYPES, level_of_theory
from quchemreport.utility_services.units import EV_PER_HARTREE

# Two ground-state logs whose energies (or zero-point energies) agree within GROUND_STATE_TOLERANCE are the
# same point: either can be used (decision D3, Thomas Cauchy, 20/12/2026; studies/2026-12-20-reference-tolerance).
# Measured on 149 pairs of tests/data at the same geometry: the same kind of job agrees to 0 or below 1e-8
# hartree (Gaussian 09 OPT, FREQ, TD, SP; ORCA single points among themselves); an ORCA optimization and a single
# point differ by 5.1e-6 to 7.3e-5 hartree (0.14 to 1.98 meV), enough to change the third decimal of an energy in
# eV: the final COSX exchange integration of ORCA moves by up to 7.7e-5 hartree at one geometry and grid with the
# SCF settings, without following their tightness (numerical noise, Slurm job 65129 of the study; once the two
# corrections are subtracted, at most 1.3e-7 hartree of the gap is left in the test data). 1e-6 sits between the
# two groups of SCF energies (any value from 1e-7 to 5e-6 splits them the same way). For zero-point energies, the
# one pair of different jobs with the same scale factor (ORCA 7 acetone OPT_FREQ and FREQ, 4.06e-6 hartree) is
# refused at 1e-6 and would be accepted from 4.1e-6.
GROUND_STATE_TOLERANCE = 1e-6       # hartree
GROUND_STATE_TYPES = {"opt", "freq"}


def _jobs(computed_data: ComputedData, i: int) -> list[str]:
    return computed_data.comp_details.general.job_type[i] or []


def imaginary(computed_data: ComputedData, i: int) -> list[float]:
    """Imaginary frequencies of a model.

    Parameters
    ----------
    computed_data : ComputedData
    i : int
        Model index (0-based, as computed_data).

    Returns
    -------
    list of float
        Its imaginary frequencies (cm-1, as negative numbers, cclib vibfreqs); [] when it has none and when its
        frequencies are not known (not a frequency job).
    """
    return [f for f in computed_data.results.freq.vibrational_freq[i] or [] if f is not None and f < 0]


def imaginary_reason(computed_data: ComputedData, i: int, state: str) -> Optional[str]:
    """Why the geometry of a model is not a minimum.

    Parameters
    ----------
    computed_data : ComputedData
    i : int
        Model index (0-based, as computed_data).
    state : str
        Name of the state in the sentence ("the ground state", "S1").

    Returns
    -------
    str or None
        A sentence for the report naming its imaginary frequencies (cm-1), None when it has none or when its
        frequencies are not known.
    """
    frequencies = imaginary(computed_data, i)
    if not frequencies:
        return None
    values = ", ".join(f"{abs(f):.0f}i" for f in frequencies)
    return f"{state} has an imaginary frequency ({values} cm-1): its geometry is not a minimum"


def level(computed_data: ComputedData, i: int) -> tuple[Optional[str], Optional[str]]:
    """Level of theory of a model, as the messages write it.

    Parameters
    ----------
    computed_data : ComputedData
    i : int
        Model index (0-based, as computed_data).

    Returns
    -------
    tuple of (str or None, str or None)
        The functional with its dispersion correction, or the method without a functional (log_data.level_of_theory),
        and the name of the basis set; None for a value that the log does not give.
    """
    general = computed_data.comp_details.general
    theory = SimpleNamespace(functional=general.functional[i], dispersion=general.dispersion[i],
                             last_theory=general.last_theory[i])
    return level_of_theory(theory), general.basis_set_name[i]


def same_level(computed_data: ComputedData, i: int, j: int) -> bool:
    """Whether two models are at one level of theory, as quality_check_engine.conformity.check_theory compares the logs
    with the values kept in computed_data: the same level_of_theory (functional with dispersion, or method), and the
    same basis set: the number of basis functions when both give it (it tells 5D and 6D apart, and two synonymous names
    have the same number), otherwise the name in lower case when both give it (the printed basis set, which
    check_theory also compares, is not kept after the conformity checks).

    Why (Codex review of 71405f4, finding B2): comparing the exact name passed Gaussian 6-31G(2df) 5D/10F with 6D/7F
    (tests/data/gaussian/mixed, 62 and 60 functions) and refused two spellings of one name.

    Parameters
    ----------
    computed_data : ComputedData
    i, j : int
        Model indexes (0-based, as computed_data).
    """
    (theory_i, name_i), (theory_j, name_j) = level(computed_data, i), level(computed_data, j)
    if theory_i != theory_j:
        return False
    sizes = computed_data.comp_details.general.basis_set_size
    if sizes[i] and sizes[j]:
        return sizes[i] == sizes[j]
    return not (name_i and name_j) or name_i.lower() == name_j.lower()


def energy_zero(computed_data: ComputedData, config_indexes: Sequence[int],
                excited: int) -> tuple[Optional[int], Optional[str]]:
    """(index of the log whose SCF energy is the ground-state zero of the optimized excited states in this medium, None),
    or (None, why none can be given) (role E).

    The candidates (ground_state_candidates) with the charge and multiplicity, in the medium and at the level of theory
    (same_level) of the excited state, that
    are converged optimizations: of type opt, with cclib optdone true (decision D1: a frequency or other job at the
    same point is not a candidate, nor the frequency step of an ORCA multi-step file, which carries the types of its
    YAML entry but has no optdone; with ORCA it may differ by up to 7.3e-5 hartree through its SCF settings. The
    frequency step of a Gaussian Link1 file prints "Optimization completed" and stays a candidate, with the energy of
    the optimization in every file of tests/data: open point, Codex review of 71405f4, finding B1;
    studies/2026-12-20-reference-tolerance), with an SCF energy; then reference_roles.choose (1e-6 hartree); then no
    imaginary frequency in the one chosen nor in a candidate of that medium and level at its geometry (a frequency log
    there tells whether the optimization reached a minimum or a saddle point). An optimization that did not converge
    is left out, not a reason to refuse the others (Thomas Cauchy, 20/12/2026: a failed attempt beside a converged
    one is common); it refuses the value only when no other optimization remains. A transition state is a valid
    reference for the ions, the pictures and the geometry, not for an adiabatic or 0-0 energy, which are differences
    between minima (decision D1).

    Why (Codex audit of 20/12/2026, findings A1 and A6; decisions D1, D2, D5 of docs/decisions/2026-12-20-reference-roles.md;
    Codex review of aad557c, findings B2, B3, F1): until 20/12/2026 the zero was the reference whatever its convergence,
    frequencies and level, and an excited state in another medium than the reference had no adiabatic energy even when a
    ground-state optimization in its medium was given (with quality_control.checks solvent and nuclear_repulsion off, the
    way to combine two media whose optimized geometries differ). Measured: butadiene in the gas phase and in water
    (tests/data/gaussian/butadiene_gas and butadiene_water), the S1 in the medium other than the reference gets 5.742 eV
    (gas) or 5.125 eV (water) instead of no value; a Hartree-Fock optimization in the gas phase
    (tests/data/gaussian/butadiene/HF_OPT, with checks.theory off) would have given the PBE0 S1 -17.908 eV.

    Parameters
    ----------
    computed_data : ComputedData
    config_indexes : sequence of int
        Entry of the YAML file of each model.
    excited : int
        Model index (0-based) of the excited state whose energy the zero is subtracted from: its medium
        (scanlog.solvent_description) and level of theory are those of the zero.

    Returns
    -------
    tuple of (int or None, str or None)
        The model index (0-based, as computed_data) and None, or None and the reason, a sentence for the report.
    """
    wavefunction, general = computed_data.results.wavefunction, computed_data.comp_details.general
    solvent = general.solvent[excited]
    candidates = ground_state_candidates(computed_data)
    if not any("opt" in _jobs(computed_data, i) for i in candidates):
        return None, "no optimization of the ground state among the log files"
    # the candidates have the charge and multiplicity of the reference; the excited state must have them too (Codex
    # review of 71405f4, finding B4: with checks.charge or checks.multiplicity off, a cation excited state got the
    # neutral ground state as its zero, which is not an excitation energy of one system)
    charges, multiplicities = computed_data.molecule.charges, computed_data.molecule.multiplicity
    candidates = [i for i in candidates
                  if charges[i] == charges[excited] and multiplicities[i] == multiplicities[excited]]
    if not candidates:
        return None, (f"no optimization of the ground state with the charge and multiplicity of this state (charge "
                      f"{charges[excited]}, multiplicity {multiplicities[excited]})")
    here = [i for i in candidates if general.solvent[i] == solvent]
    if not any("opt" in _jobs(computed_data, i) for i in here):
        return None, f"no optimization of the ground state in the medium of this state ({solvent})"
    here = [i for i in here if same_level(computed_data, i, excited)]
    optimizations = [i for i in here if "opt" in _jobs(computed_data, i)]
    if not optimizations:
        theory, basis = level(computed_data, excited)
        size = computed_data.comp_details.general.basis_set_size[excited]
        return None, (f"no optimization of the ground state at the level of this state ({theory}/{basis}"
                      + (f", {size} basis functions)" if size else ")"))
    converged = [i for i in optimizations if computed_data.results.geometry.OPT_DONE[i] is True]
    if not converged:
        return None, f"the optimization of the ground state did not converge ({computed_data.metadata.log_files[optimizations[0]]})"
    scf = [i for i in converged
           if wavefunction.total_energy_method[i] == "SCF" and wavefunction.total_molecular_energy[i] is not None]
    if not scf:
        return None, "the energy of the ground state is not an SCF energy"
    zero, reason = choose(computed_data, config_indexes, scf, lambda i: wavefunction.total_molecular_energy[i],
                          "SCF energy of the ground state")
    if zero is None:
        return None, reason
    nre = computed_data.results.geometry.nuclear_repulsion_energy_from_xyz
    saddle = next((i for i in [zero] + here if imaginary(computed_data, i) and (i == zero or same_nre(nre[i], nre[zero]))),
                  None)
    if saddle is not None:
        return None, imaginary_reason(computed_data, saddle, "the ground state")
    return zero, None


def ground_multiplicity(computed_data: ComputedData) -> Optional[int]:
    """Multiplicity of the ground state, which decides whether an emission is spin-allowed (role M)."""
    return computed_data.molecule.multiplicity[computed_data.metadata.ref_log_file_idx]


def ground_state_candidates(computed_data: ComputedData) -> list[int]:
    """Models that can serve a role of the reference: YAML types with opt or freq and no excited-state type (as
    quality_check_engine.conformity.check_reference_type), and the charge and multiplicity of the reference."""
    ref = computed_data.metadata.ref_log_file_idx
    charges, multiplicities = computed_data.molecule.charges, computed_data.molecule.multiplicity
    return [i for i in range(len(computed_data.metadata.log_files))
            if set(_jobs(computed_data, i)) & GROUND_STATE_TYPES and not set(_jobs(computed_data, i)) & EXCITED_GEOMETRY_TYPES
            and charges[i] == charges[ref] and multiplicities[i] == multiplicities[ref]]


def n_electron_candidates(computed_data: ComputedData) -> list[int]:
    """Models that can be the N-electron system of the ions (role N): the ground-state candidates and the single points
    (type sp, no excited-state type) with the charge and multiplicity of the reference. A single point of the neutral
    molecule in the medium of the ions, at the reference geometry, is the usual way to compute the ions in a solvent
    (tests/data/gaussian/h2co SP_SMD, docs/decisions/2026-12-04-solvent-consistency.md)."""
    ref = computed_data.metadata.ref_log_file_idx
    charges, multiplicities = computed_data.molecule.charges, computed_data.molecule.multiplicity
    single_points = [i for i in range(len(computed_data.metadata.log_files))
                     if "sp" in _jobs(computed_data, i) and not set(_jobs(computed_data, i)) & EXCITED_GEOMETRY_TYPES
                     and charges[i] == charges[ref] and multiplicities[i] == multiplicities[ref]]
    return sorted(set(ground_state_candidates(computed_data)) | set(single_points))


def _priority(computed_data: ComputedData, config_indexes: Sequence[int], i: int) -> tuple:
    """Order of preference among equivalent candidates (decision D2): the flagged log, then opt and freq in one log,
    then opt, then freq, then a single point (role N), then the model index: the order of the steps within a log, and
    the order of the YAML file between logs (Codex review of 20/12/2026: two equivalent logs of different files are
    chosen by that order, which can change the log named and the data it carries, e.g. its atomic charges).

    "opt and freq in one log" is a property of the file (its YAML entry), not of the step: since the types are given
    step by step (scanlog.step_types, 20/12/2026), the optimization step of a Gaussian opt freq file has the type opt
    alone, and it had lost its priority over a separate optimization of the same energy (Codex review of ce581b5,
    finding F1: camphor OPT.log step 1 against a copy of it typed opt, the copy became the energy zero by the order
    of the YAML file). config.Config.choose_reference also prefers the [opt, freq] entry."""
    # a reference chosen by quchemreport (no reference: true in the YAML file) is not a choice of the user (D4)
    flagged = (not computed_data.metadata.reference_automatic
               and config_indexes[i] == config_indexes[computed_data.metadata.ref_log_file_idx])
    jobs = set(_jobs(computed_data, i))
    file_jobs = set().union(*(_jobs(computed_data, j) for j in range(len(config_indexes))
                              if config_indexes[j] == config_indexes[i]))
    kind = 0 if jobs & GROUND_STATE_TYPES and GROUND_STATE_TYPES <= file_jobs else \
        1 if "opt" in jobs else 2 if "freq" in jobs else 3
    return (not flagged, kind, i)


def by_priority(computed_data: ComputedData, config_indexes: Sequence[int], candidates: Sequence[int]) -> list[int]:
    """The candidates, the preferred one first (_priority)."""
    return sorted(candidates, key=lambda i: _priority(computed_data, config_indexes, i))


def choose(computed_data: ComputedData, config_indexes: Sequence[int], candidates: Sequence[int],
           value: Callable[[int], float], what: str) -> tuple[Optional[int], Optional[str]]:
    """(candidate used, None) or (None, reason), from candidates that all meet the conditions of the role (decision D2).

    Equivalent candidates (values within GROUND_STATE_TOLERANCE): the preferred one (_priority). Candidates that
    disagree: none, the reason naming the files and the spread, unless the flagged log is among them: then it is
    used, with a note that gives the spread.

    Parameters
    ----------
    computed_data : ComputedData
    config_indexes : sequence of int
        Entry of the YAML file of each model.
    candidates : sequence of int
        Non-empty.
    value : callable
        Value (hartree) compared for candidate i.
    what : str
        Name of the value in the messages, e.g. "zero-point energy of the ground state".
    """
    ordered = by_priority(computed_data, config_indexes, candidates)
    values = {i: value(i) for i in ordered}
    low, high = min(values, key=values.get), max(values, key=values.get)
    spread = values[high] - values[low]
    if spread <= GROUND_STATE_TOLERANCE:
        return ordered[0], None
    log_files = computed_data.metadata.log_files
    files = ", ".join(log_files[i] for i in ordered)
    size = f"{spread:.1e} hartree ({spread * EV_PER_HARTREE * 1000:.2f} meV)"
    flagged = ordered[0] if _priority(computed_data, config_indexes, ordered[0])[0] is False else None
    if flagged is not None:
        messages.note(f"the {what} differs by {size} between {files}; {log_files[flagged]} (reference: true) is used.")
        return flagged, None
    return None, (f"the {what} differs by {size} between {files}: mark the log to use with reference: true")
