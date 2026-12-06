"""Put the atoms of a log in the order of the reference when they are listed in another order.

Why (06/12/2026, audit point A2, the maintainer's decision): two calculations of the same conformer
can list the atoms in another order (a structure rebuilt, an input written by hand). Asking the
user to rerun them wastes costly calculations; instead, the atoms are matched with RDKit (same
graph, then the numbering that superimposes the geometries) and every per-atom field of the parsed
model is put in the order of the reference, once, right after reading, so that the rest of the
program sees the logs in the same order. Before, such a log passed the nuclear repulsion check and
the condensed Fukui functions subtracted the charges of different atoms (tests/data
gaussian/h2co/SPplus_permuted: O -0.7188 instead of -0.4436, H +0.0438 instead of -0.2527).

The orientation is not changed: a log whose program chose another orientation (Gaussian standard
orientation of SPplus_permuted) keeps it, and the grids that need the orientation of the reference
are skipped with a warning, as before (data_enrichment.reactivity, geometry.same_geometry).

Per-atom fields of LogData (found by comparing gaussian/hcfclbr/TD with TD_permuted field by field,
tests/test_atom_order.py, which fails on any per-atom field left out): atoms, starting and final
coordinates, bonds, basis set (pickled cclib gbasis, one entry per atom, and its MD5), AO names and
the AO axis of the MO coefficients, core electrons (ECP), Mulliken / Hirshfeld / CM5 charges,
vibrational displacements. Molecular quantities (energies, moments, transition dipoles, excited
states in the MO basis) do not depend on the order.
"""
import hashlib
import pickle
import re
from typing import List, Optional, Sequence

import numpy as np

from quchemreport.utility_services import molecule_graph
from quchemreport.utility_services.geometry import superposition_rmsd
from quchemreport.utility_services.parameters import SAME_CONFORMER_RMSD

# Atom numberings tried at most: the graph automorphisms of the reference (equivalent atoms, e.g.
# the hydrogens of a methyl group) times the matchings of the other log. A numbering that
# superimposes within SAME_CONFORMER_RMSD is taken at once, so the search usually stops early.
MAX_MATCHES = 100000

AO_NAME = re.compile(r"^([A-Za-z]+)(\d+)_(.*)$")   # cclib aonames: "C1_2PX", "Cl4_3S"


def atom_permutation(ref_Z: Sequence[int], ref_coords, atoms_Z: Sequence[int], coords,
                     tol: float = SAME_CONFORMER_RMSD) -> Optional[List[int]]:
    """Numbering that puts the atoms of a geometry in the order of the reference, or None.

    Parameters
    ----------
    ref_Z, atoms_Z : sequence of int
        Atomic numbers of the reference and of the other geometry.
    ref_coords, coords : array_like (n, 3)
        Coordinates (Angstrom), any orientation.
    tol : float, optional
        Largest RMSD (Angstrom) after superposition, parameters.SAME_CONFORMER_RMSD by default.

    Returns
    -------
    list of int or None
        ``perm`` with atom i of the reference = atom ``perm[i]`` of the other geometry: the same
        bonds (RDKit graph from the distances, molecule_graph.connectivity_molecule) and an RMSD
        below ``tol`` once superimposed; None when no numbering does (other formula, other
        graph, other conformer or mirror image: conformity.check_same_conformer then stops).
    """
    if sorted(ref_Z) != sorted(atoms_Z):
        return None
    ref_coords = np.asarray(ref_coords, dtype=float).reshape(-1, 3)
    coords = np.asarray(coords, dtype=float).reshape(-1, 3)
    if list(ref_Z) == list(atoms_Z) and superposition_rmsd(coords, ref_coords) <= tol:
        return list(range(len(atoms_Z)))
    reference = molecule_graph.connectivity_molecule(ref_Z, ref_coords)
    other = molecule_graph.connectivity_molecule(atoms_Z, coords)
    if reference.GetNumBonds() != other.GetNumBonds():
        return None
    # Same number of atoms and bonds: a match of the whole reference is a graph isomorphism
    for match in other.GetSubstructMatches(reference, uniquify=False, useChirality=False,
                                           maxMatches=MAX_MATCHES):
        if superposition_rmsd(coords[list(match)], ref_coords) <= tol:
            return list(match)
    return None


def _ao_permutation(ao_names: Sequence[str], perm: Sequence[int]):
    """Order of the atomic orbitals and their new names for the atom numbering ``perm``."""
    blocks = {}
    for k, name in enumerate(ao_names):
        found = AO_NAME.match(name)
        if found is None:
            raise ValueError(f"atomic orbital name {name!r} without atom number")
        blocks.setdefault(int(found.group(2)) - 1, []).append(k)
    order, names = [], []
    for new, old in enumerate(perm):
        for k in blocks.get(old, []):
            element, _, orbital = AO_NAME.match(ao_names[k]).groups()
            order.append(k)
            names.append(f"{element}{new + 1}_{orbital}")
    if sorted(order) != list(range(len(ao_names))):
        raise ValueError("atomic orbitals that belong to no atom")
    return order, names


def reorder_atoms(model, perm: Sequence[int]) -> None:
    """Put every per-atom field of a parsed model (LogData) in the order ``perm``, in place.

    Parameters
    ----------
    model : LogData
    perm : list of int
        Atom i of the new order = atom ``perm[i]`` of the model (atom_permutation).
    """
    perm = list(perm)
    molecule, general = model.molecule, model.comp_details.general
    geometry, wavefunction = model.results.geometry, model.results.wavefunction

    def take(section, field):
        """Reorder one per-atom list field (the models refuse None: absent fields are left)."""
        values = getattr(section, field)
        if values is not None:
            setattr(section, field, [values[p] for p in perm])

    take(molecule, "atoms_Z")
    take(molecule, "starting_geometry")
    if geometry.elements_3D_coords is not None:
        coords = np.asarray(geometry.elements_3D_coords, dtype=float).reshape(-1, 3)[perm]
        geometry.elements_3D_coords = coords.reshape(-1).tolist()
        # recomputed as scanlog computes it, so that the bonds are those of a log read in this order
        molecule.connectivity.atom_pairs = molecule_graph.bond_pairs(molecule.atoms_Z, coords)
    take(general, "core_electrons_per_atoms")
    if general.basis_set is not None:
        gbasis = pickle.loads(bytes(general.basis_set, "utf-8"))
        basis = pickle.dumps([gbasis[p] for p in perm], protocol=0)
        general.basis_set, general.basis_set_md5 = basis.decode(), hashlib.md5(basis).hexdigest()
    if general.ao_names is not None:
        order, general.ao_names = _ao_permutation(general.ao_names, perm)
        if wavefunction.MO_coefs is not None:
            wavefunction.MO_coefs = np.asarray(wavefunction.MO_coefs)[..., order].tolist()
    for field in ("Mulliken_partial_charges", "Hirshfeld_partial_charges", "CM5_partial_charges"):
        take(wavefunction, field)
    if model.results.freq.vibration_disp is not None:
        model.results.freq.vibration_disp = [[mode[p] for p in perm] for mode in model.results.freq.vibration_disp]
