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

Step 1 (this version, a refactor): E and M are asked here, and still answered by the flagged reference with
the conditions relaxed_states._adiabatic_reason applied until 20/12/2026. The next steps choose among the
ground-state candidates, never by the order of the YAML file.
"""
from typing import Optional

from quchemreport.utility_services.computed_data import ComputedData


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
