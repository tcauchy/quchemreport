#! /usr/bin/env python3
## -*- encoding: utf-8 -*-

## Functions for calculating molecular orbitals and electron density differences.
"""Grid computations: molecular orbitals, densities, density differences, electrostatic potential,
Fukui functions, and conceptual DFT indices.

Orbitals and densities are evaluated with QMCkl (qmckl_backend) on a regular grid (bohr) that
covers the molecule with a margin of parameters.GRID_MARGIN (5 bohr), with a step of
parameters.GRID_STEP (0.075 bohr) by default. The former engine, orbkit, was removed on
29/11/2026 (QMCkl had replaced it by default on 19/11/2026: faster, mixed Cartesian/spherical
basis sets, core correction of the MEP; comparisons in validation/).

Effective core potentials are taken into account through the core electrons read by cclib:
the nuclear charges seen by the orbitals are Z minus the core electrons (nuclear_charges), and
inconsistent electron counts are detected before any grid is computed (electron_count_error).
"""

import re
import numpy as np
from quchemreport.utility_services.parameters import GRID_STEP

from quchemreport.utility_services.log_data import LogData

from quchemreport.data_enrichment import qmckl_backend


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


def _mo_index(label, homo):
    """Zero-based MO index from an int or a label such as 'homo', 'lumo+2' (syntax of MO_list in
    the YAML file, docs/configuration.md)."""
    if isinstance(label, (int, np.integer)):
        return int(label)
    m = re.fullmatch(r"(homo|lumo)\s*([+-]\s*\d+)?", str(label).strip().lower())
    if m is None:
        raise ValueError(f"Unsupported MO label {label!r}")
    offset = int(m.group(2).replace(" ", "")) if m.group(2) else 0
    return homo + offset + (1 if m.group(1) == "lumo" else 0)


## Calculations
def MO(data_model: LogData, MO_list, spin="none", grid_step=GRID_STEP, nproc=4):
    """Molecular orbitals of a model on the grid.

    Parameters
    ----------
    data_model : LogData
        Model with the basis set and the MO coefficients.
    MO_list : list of int or str
        Orbitals: 0-based indexes, or labels such as ``"homo"``, ``"lumo+2"``.
    spin : str, optional
        ``"alpha"``, ``"beta"`` (unrestricted calculations) or ``"none"`` (restricted).
    grid_step : float, optional
        Step of the grid (bohr).
    nproc : int, optional
        Threads.

    Returns
    -------
    MOs : numpy.ndarray
        One grid per orbital, shape (len(MO_list), nx, ny, nz).
    X, Y, Z : numpy.ndarray
        Meshgrids of the points (bohr).
    """

    wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
    X, Y, Z = wf.grid(grid_step)
    spin_index = 1 if spin == "beta" else 0
    homo = data_model.results.wavefunction.homo_indexes[spin_index]
    return wf.mo([_mo_index(i, homo) for i in MO_list], spin_index, X, Y, Z), X, Y, Z


def nto_pair(data_model: LogData, hole, electron, grid_step=GRID_STEP, nproc=4, reduction=1):
    """Discretize two NTOs expressed in the reference atomic-orbital basis.

    reduction=k keeps every k-th point of the grid (the points are those of the
    full grid; with qmckl only these points are evaluated)."""
    coefficients = [np.asarray(hole, dtype=float), np.asarray(electron, dtype=float)]
    if any(len(c) != data_model.comp_details.general.basis_set_size for c in coefficients):
        raise ValueError("NTO coefficients do not match the reference basis")
    s = (slice(None, None, max(1, int(reduction))),) * 3
    wf = qmckl_backend.Wavefunction(data_model, nproc=nproc)
    X, Y, Z = (g[s] for g in wf.grid(grid_step))
    return wf.orbitals(np.array(coefficients), X, Y, Z), X, Y, Z
