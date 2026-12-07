"""Electrons described by the orbitals of a model: nuclear charges seen by the valence electrons
(effective core potentials), number of valence electrons, and the check that the occupied
orbitals hold them. Used before the grid computations (data_enrichment.wavefunction, reactivity),
by electrostatic_potential and by qmckl_backend (occupations).

Moved from orbitals_on_grid.py, unchanged (step 10 of the review, point 10.6, 05/12/2026).
"""

import numpy as np
from quchemreport.utility_services.log_data import LogData


def nuclear_charges(data_model: LogData):
    """Nuclear charges seen by the valence electrons: Z minus the core electrons replaced by an
    effective core potential (cclib coreelectrons; 0 for all-electron basis sets)."""
    Z = np.asarray(data_model.molecule.atoms_Z, dtype=float)
    core = data_model.comp_details.general.core_electrons_per_atoms
    return Z - np.asarray(core, dtype=float) if core is not None and len(core) == len(Z) else Z


def valence_electrons(data_model: LogData):
    """Electrons described by the orbitals: sum(Z) - ECP core electrons - charge."""
    return int(round(np.sum(nuclear_charges(data_model)))) - data_model.molecule.charge


def electron_count_error(data_model: LogData):
    """None if the occupied orbitals (HOMO indexes) hold valence_electrons(); otherwise a message.
    A mismatch means, for instance, ECP core electrons that cclib did not read: the density
    would then be built on the wrong orbitals."""
    homos = data_model.results.wavefunction.homo_indexes
    if not homos:
        return None
    if len(homos) == 1:   # restricted, ROHF included: the HOMO is the highest singly occupied MO
        held = 2 * (homos[0] + 1) - (data_model.molecule.multiplicity - 1)
    else:
        held = sum(h + 1 for h in homos)
    expected = valence_electrons(data_model)
    if held == expected:
        return None
    return (f"the occupied orbitals hold {held} electrons but sum(Z) - core electrons - charge = {expected} "
            "(effective core potential not read by cclib?)")
