"""Computations of the report: representations of the molecule (topologies of the logs).

Moved from compute.py, unchanged (step 7 of the review, 04/12/2026).
"""

from collections import defaultdict
import json
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services import messages


def serialize_topology(atom_pairs, atoms_Z):
    """Canonical JSON of a topology (sorted bonds and atomic numbers), to group models with the same one."""
    data = {
        "atom_pairs": sorted([sorted(pair) for pair in atom_pairs]),
        "atoms_Z": atoms_Z,
    }
    return json.dumps(data, sort_keys=True)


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
