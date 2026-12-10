"""Computations of the report: representations of the molecule (topologies of the logs).

Moved from compute.py, unchanged (step 7 of the review, 04/12/2026).
"""

from collections import defaultdict
import json
import numpy as np
from quchemreport.utility_services.computed_data import ComputedData, reference_first
from quchemreport.utility_services import messages


def serialize_topology(atom_pairs, atoms_Z):
    """Canonical JSON of a topology (sorted bonds and atomic numbers), to group models with the same one."""
    data = {
        "atom_pairs": sorted([sorted(pair) for pair in atom_pairs]),
        "atoms_Z": atoms_Z,
    }
    return json.dumps(data, sort_keys=True)


# Two geometries share one table when no coordinate differs by more than this (Angstrom): the
# tables print 4 decimals. Looser than parameters.SAME_GEOMETRY_ATOL (1e-4, the same geometry
# for the grids), on purpose: here only the printed numbers matter.
SAME_GEOMETRY_TOL = 5e-4


def geometry_groups(computed_data: ComputedData):
    """Models grouped by geometry, the group of the reference first, in
    ``derived.molecule.geometry_groups`` (lists of model indexes).

    Only the reference geometry and the geometries that differ from it (optimizations of
    ions or excited states) are worth a table: the frequency, TD and single-point models
    computed at the reference geometry repeated the same table (nine tables for the acetone
    test series instead of three). Models with the same geometry share one table; the first
    model of a group (the reference for its group) gives the coordinates printed, the others
    are compared to them. Computed by the report (report_generator.molecule) until 10/12/2026
    (audit point E1: every comparison of numbers in data_enrichment).
    """
    ref_id = computed_data.metadata.ref_log_file_idx
    all_atoms = computed_data.results.geometry.elements_3D_coords
    groups = []
    for i in reference_first(len(all_atoms), ref_id):
        if all_atoms[i] is None or computed_data.molecule.atoms_Z[i] is None:
            continue
        atoms = np.array(all_atoms[i], dtype=float).reshape((-1, 3))
        for coords, members in groups:
            if coords.shape == atoms.shape and np.max(np.abs(coords - atoms)) <= SAME_GEOMETRY_TOL:
                members.append(i)
                break
        else:
            groups.append((atoms, [i]))
    computed_data.derived.molecule.geometry_groups = [members for _, members in groups]


def compute_molecule_representations(computed_data: ComputedData):
    
    """Group the models by molecular topology (same atoms and bonds).

    The first model of each group (the reference for its own group) gets the list of the
    group in ``derived.molecule.topology_groups``: one topology picture is drawn per group.
    """
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing Molecule Representations")
    messages.info("=================================================================")
    
    
    log_files = computed_data.metadata.log_files
    ref_id = computed_data.metadata.ref_log_file_idx

    all_atom_pairs = computed_data.molecule.connectivity.atom_pairs
    all_atoms_Z = computed_data.molecule.atoms_Z

    # Group by topology
    seen = defaultdict(list)
    for log_idx, log_file in enumerate(log_files):
        atom_pairs = all_atom_pairs[log_idx]
        atoms_Z = all_atoms_Z[log_idx]
        
        if atom_pairs is None or atoms_Z is None:
            continue

        key = serialize_topology(atom_pairs, atoms_Z)
        seen[key].append(log_idx)

    # Create groups of logfiles by equivalent topologies
    groups = []
    for group in seen.values():
        if ref_id in group:
            group.remove(ref_id)
            group.insert(0, ref_id)
        groups.append(group)
        
    for group in groups:
        base_log_idx = group[0]
        
        computed_data.derived.molecule.topology_groups[base_log_idx] = group
        
        sources = ", ".join([log_files[i] for i in group])
        messages.info(f"Same molecule topology for : {sources}")
