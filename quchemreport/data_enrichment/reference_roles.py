"""The ground-state log used for each role of the reference (design approved by Thomas Cauchy on 20/12/2026,
docs/decisions/2026-12-20-reference-roles.md).

The YAML flag ``reference: true`` marks one log, and until 20/12/2026 that log served every use of "the
reference". The uses need different things (Codex audit of 20/12/2026, validation/audit_codex_20261219/AUDIT.md,
findings A1 and B1):

- E, energy zero of the optimized excited states (adiabatic, 0-0, state-specific absorption): a ground-state
  minimum in the medium and at the level of the excited state;
- Z, zero-point energy of the ground state for the 0-0 energy;
- M, spin of the ground state (whether an emission is spin-allowed);
- N, the N-electron system of the ions (reactivity);
- P, the orbitals of the grids (quality_check_engine.conformity.select_reference_data);
- G, the identity and geometry shown (the reference itself).

E and M are asked here (energy_zero, ground_multiplicity), still answered by the flagged reference with the
conditions relaxed_states._adiabatic_reason applied until 20/12/2026 (step 1, f58ccf7). The roles are to choose
among the ground-state candidates (ground_state_candidates) with one rule (choose) and its tolerance
(GROUND_STATE_TOLERANCE), never by the order of the YAML file: the next steps use them, role by role; Z
(relaxed_states._ground_state_zpe) and N (reactivity.n_electron_system) since 20/12/2026.
"""
from typing import Callable, Optional, Sequence

from quchemreport.utility_services import messages
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.log_data import EXCITED_GEOMETRY_TYPES
from quchemreport.utility_services.units import EV_PER_HARTREE

# Two ground-state logs whose energies (or zero-point energies) agree within GROUND_STATE_TOLERANCE are the
# same point: either can be used (decision D3, Thomas Cauchy, 20/12/2026; studies/2026-12-20-reference-tolerance).
# Measured on 149 pairs of tests/data at the same geometry: the same kind of job agrees to 0 or below 1e-8
# hartree (Gaussian 09 OPT, FREQ, TD, SP; ORCA single points among themselves); an ORCA optimization and a single
# point differ by 5.1e-6 to 7.3e-5 hartree (0.14 to 1.98 meV; final COSX exchange integration under the tighter
# settings of the optimization), enough to change the third decimal of an energy in eV. 1e-6 sits between the two
# groups; any value from 1e-7 to 5e-6 splits them the same way.
GROUND_STATE_TOLERANCE = 1e-6       # hartree
GROUND_STATE_TYPES = {"opt", "freq"}


def _jobs(computed_data: ComputedData, i: int) -> list[str]:
    return computed_data.comp_details.general.job_type[i] or []


def energy_zero(computed_data: ComputedData, solvent: Optional[str]) -> tuple[Optional[int], Optional[str]]:
    """(index of the log whose SCF energy is the ground-state zero of the optimized excited states in this medium, None),
    or (None, why none can be given).

    Parameters
    ----------
    computed_data : ComputedData
    solvent : str or None
        Medium of the excited state (scanlog.solvent_description).
    """
    wavefunction, general = computed_data.results.wavefunction, computed_data.comp_details.general
    ref = computed_data.metadata.ref_log_file_idx
    if not any("opt" in _jobs(computed_data, j) for j in range(len(general.job_type))):
        return None, "no optimization of the ground state among the log files"
    if wavefunction.total_energy_method[ref] != "SCF" or wavefunction.total_molecular_energy[ref] is None:
        return None, "the energy of the reference is not an SCF energy"
    if general.solvent[ref] != solvent:
        return None, "the reference is in another medium"
    return ref, None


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
    then opt, then freq, then a single point (role N), then the order of the steps (models are numbered in the order
    of the steps of each log)."""
    # a reference chosen by quchemreport (no reference: true in the YAML file) is not a choice of the user (D4)
    flagged = (not computed_data.metadata.reference_automatic
               and config_indexes[i] == config_indexes[computed_data.metadata.ref_log_file_idx])
    jobs = set(_jobs(computed_data, i))
    kind = 0 if GROUND_STATE_TYPES <= jobs else 1 if "opt" in jobs else 2 if "freq" in jobs else 3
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
