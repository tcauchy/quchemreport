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
from quchemreport.utility_services.geometry import kabsch_rotation, superposition_rmsd
from quchemreport.utility_services.parameters import SAME_CONFORMER_RMSD

# Matching of two geometries of the same bond graph (06/12/2026, audit point A3: enumerating the graph
# automorphisms with RDKit, as first done here, reached 100000 numberings in 17 s for an 85-atom molecule
# and 30 s for a 408-atom cage, tests/data/geometries mol03 and mol10, without reaching the best one).
# Atoms only correspond within their class of equivalent atoms (RDKit canonical ranks without breaking
# ties, which do not depend on the numbering). Three anchor atoms of small classes give the candidate
# superpositions (candidates filtered by their distances, ANCHOR_DISTANCE_TOL); for each one the atoms
# are assigned class by class to the nearest ones (Hungarian algorithm, scipy linear_sum_assignment),
# and the superposition is refined MATCH_REFINEMENTS times.
ANCHOR_DISTANCE_TOL = 0.2   # Angstrom; same conformer: interatomic distances equal within ~0.01 A
MATCH_REFINEMENTS = 5
MAX_ANCHOR_TRIPLES = 5000

AO_NAME = re.compile(r"^([A-Za-z]+)(\d+)_(.*)$")   # cclib aonames: "C1_2PX", "Cl4_3S"


def _graph(atoms_Z, coords):
    """Bond set and equivalence classes (canonical ranks) of a geometry."""
    from rdkit import Chem
    mol = molecule_graph.connectivity_molecule(atoms_Z, coords)
    bonds = {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in mol.GetBonds()}
    ranks = [int(r) for r in Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False)]
    return bonds, ranks


def _anchors(coords, ranks):
    """Three atoms of the smallest classes, as far from collinear as possible."""
    size = {r: ranks.count(r) for r in set(ranks)}
    order = sorted(range(len(ranks)), key=lambda i: (size[ranks[i]], i))
    first = order[0]
    second = max(order[:max(3, len(order) // 4)], key=lambda i: (np.linalg.norm(coords[i] - coords[first]), -size[ranks[i]]))
    def area(i):
        return np.linalg.norm(np.cross(coords[second] - coords[first], coords[i] - coords[first]))
    third = max((i for i in order if i not in (first, second)), key=lambda i: (round(area(i), 1), -size[ranks[i]]), default=None)
    return [a for a in (first, second, third) if a is not None]


def best_match(ref_Z, ref_coords, atoms_Z, coords, tol=SAME_CONFORMER_RMSD):
    """Numbering of the atoms of a geometry that best superimposes it on a reference of the same graph.

    Parameters
    ----------
    ref_Z, atoms_Z : sequence of int
    ref_coords, coords : array_like (n, 3)
        Angstrom, any orientation (rotations only: give the mirror image to test chirality).
    tol : float, optional
        The search stops at the first numbering below this RMSD.

    Returns
    -------
    (list of int or None, float)
        ``perm`` (atom i of the reference = atom ``perm[i]``) and its RMSD after superposition, the
        best found; (None, inf) when the formulas or the bond graphs differ.
    """
    from scipy.optimize import linear_sum_assignment

    ref_coords = np.asarray(ref_coords, dtype=float).reshape(-1, 3)
    coords = np.asarray(coords, dtype=float).reshape(-1, 3)
    if sorted(ref_Z) != sorted(atoms_Z):
        return None, float("inf")
    ref_bonds, ref_ranks = _graph(ref_Z, ref_coords)
    bonds, ranks = _graph(atoms_Z, coords)
    if len(ref_bonds) != len(bonds) or sorted(ref_ranks) != sorted(ranks):
        return None, float("inf")
    by_rank = {}
    for i, r in enumerate(ranks):
        by_rank.setdefault(r, []).append(i)
    ref_by_rank = {}
    for i, r in enumerate(ref_ranks):
        ref_by_rank.setdefault(r, []).append(i)
    p, q = coords - coords.mean(axis=0), ref_coords - ref_coords.mean(axis=0)

    def assign(rotated):
        perm = [0] * len(ref_Z)
        for r, ref_atoms in ref_by_rank.items():
            atoms = by_rank[r]
            cost = ((q[ref_atoms][:, None, :] - rotated[atoms][None, :, :]) ** 2).sum(axis=2)
            rows, cols = linear_sum_assignment(cost)
            for a, b in zip(rows, cols):
                perm[ref_atoms[a]] = atoms[b]
        return perm

    anchors = _anchors(q, ref_ranks)
    def d(x, i, j):
        return np.linalg.norm(x[i] - x[j])
    best, best_rmsd, tried = None, float("inf"), 0
    for c0 in by_rank[ref_ranks[anchors[0]]]:
        for c1 in by_rank[ref_ranks[anchors[1]]]:
            if c1 == c0 or abs(d(p, c0, c1) - d(q, anchors[0], anchors[1])) > ANCHOR_DISTANCE_TOL:
                continue
            for c2 in (by_rank[ref_ranks[anchors[2]]] if len(anchors) > 2 else [None]):
                if c2 is not None and (c2 in (c0, c1)
                                       or abs(d(p, c0, c2) - d(q, anchors[0], anchors[2])) > ANCHOR_DISTANCE_TOL
                                       or abs(d(p, c1, c2) - d(q, anchors[1], anchors[2])) > ANCHOR_DISTANCE_TOL):
                    continue
                tried += 1
                if tried > MAX_ANCHOR_TRIPLES:
                    break
                chosen = [c for c in (c0, c1, c2) if c is not None]
                rotation = kabsch_rotation(p[chosen], q[anchors[:len(chosen)]])
                perm = assign(p @ rotation.T)
                for _ in range(MATCH_REFINEMENTS):
                    rotation = kabsch_rotation(p[perm], q)
                    new = assign(p @ rotation.T)
                    if new == perm:
                        break
                    perm = new
                if {frozenset((perm[a], perm[b])) for a, b in map(tuple, ref_bonds)} != bonds:
                    continue   # the assignment must keep the bonds
                rmsd = superposition_rmsd(coords[perm], ref_coords)
                if rmsd < best_rmsd:
                    best, best_rmsd = perm, rmsd
                if best_rmsd <= tol:
                    return best, best_rmsd
    return best, best_rmsd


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
        bonds (molecule_graph.connectivity_molecule) and an RMSD below ``tol`` once superimposed
        (best_match); None when no numbering does (other formula, other graph, other conformer or
        mirror image: conformity.check_same_conformer then stops).
    """
    ref_coords = np.asarray(ref_coords, dtype=float).reshape(-1, 3)
    coords = np.asarray(coords, dtype=float).reshape(-1, 3)
    if list(ref_Z) == list(atoms_Z) and superposition_rmsd(coords, ref_coords) <= tol:
        return list(range(len(atoms_Z)))
    perm, rmsd = best_match(ref_Z, ref_coords, atoms_Z, coords, tol)
    return perm if perm is not None and rmsd <= tol else None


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
    take(molecule, "atoms_masses")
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
