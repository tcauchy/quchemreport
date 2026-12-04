"""Computations of the report: everything that is not read directly in the log files.

compute_data fills a ComputedData object from the parsed models and the conformity results,
running only the computations needed by the outputs asked in the YAML file (ComputeFlags):
labels and grids of the requested molecular orbitals, molecular electrostatic potential and
its extrema on the molecular surface, population analysis, conceptual DFT indices and Fukui
functions, spectra, transitions, electron density differences and natural transition orbitals
of the excited states and of the optimized excited states.

Grids are computed on the model chosen by the conformity tests (``data_for_discretization``):
the reference, or a log at the same geometry that has the basis set and the MO coefficients.
When no log has them, the grid outputs are skipped with a warning. Grids use a step of
GRID_STEP (0.075 bohr) and settings.nproc threads (resources.nproc, 20 when omitted).

Naming of the single points used for the Fukui functions: "SP plus" is the system with one
more electron (N+1, the anion of a neutral molecule), used for f+; "SP minus" the system with
one electron less (N-1, the cation), used for f-.
"""

from collections import defaultdict
import json
import os
import re
import sys
from typing import Any, Dict, List, Optional, Union

import numpy as np

from quchemreport.config.config import Config
from quchemreport.data_enrichment import TD2UVvis, calc_orb, mep_surface
from quchemreport.data_enrichment.nto import build_nto_pairs, X_NORM_COMPLETE_THRESHOLD
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.utility_services.computed_data import ComputedData, FukuiData, MODiagramsComputedData, init_computed_data
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services import molecule_graph
from quchemreport.utility_services.validated_data import ValidatedData
from quchemreport.utility_services.settings import Settings
from quchemreport.utility_services.parameters import (SPECTRUM_FWHM, GRID_STEP, SELECTION_BAND_SHARE,
                                                       SELECTION_MAX_STATES, SAME_GEOMETRY_ATOL)
from quchemreport.data_enrichment import state_selection
from quchemreport.data_enrichment.chiroptics import (is_chiral, transition_dipole, rotatory_strengths_velocity,
                                                     dissymmetry_factor)
from quchemreport.utility_services.geometry import same_geometry
from quchemreport.utility_services.units import (ANGSTROM_PER_BOHR, NM_PER_CM, RADIATIVE_RATE_PER_F_CM1_SQUARED,
                                                 hartree_from_cm1_cclib)
from quchemreport.utility_services.naming import spin_letter, state_number

# The number of threads of the grid computations is given to the functions (nproc, from
# settings.Settings.nproc). It was the global variable compute.nproc until 02/12/2026 (review
# step 5), changed by compute_data only when resources.nproc was given: a second report in the
# same process without it kept the value of the first one, and the console said "(default)".



def normalize_et_energies_format(et_energies: Optional[Union[List[float], Dict[str, Any]]]) -> Optional[List[float]]:
    """Excited state energies as a list (cm-1), whatever the format given by cclib.

    cclib gives a list for Gaussian and, for some ORCA versions, a dict of spectra; the
    energies of the absorption spectrum through the electric transition dipoles are taken.

    Returns
    -------
    list of float or None
    """
    # Cases where no et_energies are available
    if et_energies is None:
        return None

    # Case where et_energies is already a list
    if isinstance(et_energies, list):
        return et_energies

    # Case where et_energies is a dictionary corresponding to the ORCA format
    if isinstance(et_energies, dict):
        key = 'ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS'
        if (
            key in et_energies
            and isinstance(et_energies[key], list)
            and et_energies[key]
            and isinstance(et_energies[key][0], list)
        ):
            return et_energies[key][0]

    # Default Case : Return None
    return None


def format_MO_label(acronym, offset):
    """Label of an orbital from its acronym and offset: (homo, 0) -> homo, (lumo, 2) -> lumo+2."""
    if offset == 0:
        return acronym
    return f"{acronym}{f'+{offset}' if offset > 0 else offset}"


def compute_MO_labels_and_indexes(log_data: LogData, config: Config, log_file):
    
    """Labels and indexes of the orbitals of ``MO_analysis.MO_list`` for one model.

    Labels such as ``homo-1`` or ``lumo+2`` are converted into orbital indexes (0-based)
    from the HOMO indexes; labels that do not exist in the model (homo+n, lumo-n, outside
    the kept orbitals) are dropped with a warning. Unrestricted calculations give one list
    per spin, with ``_alpha`` / ``_beta`` labels.

    Parameters
    ----------
    log_data : LogData
    config : Config
    log_file : str
        Name of the log, for the warning.

    Returns
    -------
    MO_labels, MO_indexes : list of list, or (None, None)
        One list per spin; None when the model has no orbital data.
    """
    MO_list_labels = config.output.include.wavefunction.MO_analysis.MO_list
    HO_ind = log_data.results.wavefunction.homo_indexes
    MO_number_kept = log_data.results.wavefunction.MO_number_kept

    
    # Skip if no data to compute
    if (
        MO_list_labels == None
        or HO_ind == None
        or MO_number_kept == None
    ):
        return None, None
    
    max_MO_index = MO_number_kept - 1
    warning = False
    
    # Parsing MO_list_labels
    label_data = []
    for label in MO_list_labels:
        m = re.fullmatch(r"(homo|lumo)([+-]?\d*)", label.lower())
        if m:
            label_data.append((m.group(1), int(m.group(2) or 0)))
        else:
            warning = True
    
    # Filtering invalid labels in MO_list
    valid_labels = []
    for (acronym,offset) in label_data:
        w = False
        if acronym == "homo" and offset > 0:
            w = True
        if acronym == "lumo" and offset < 0:
            w = True
        # same index as below: lumo+n is homo + n + 1
        shift = offset + (1 if acronym == "lumo" else 0)
        if HO_ind[0] + shift < 0 or HO_ind[0] + shift > max_MO_index:
            w = True
        if len(HO_ind) == 2 and (HO_ind[1] + shift < 0 or HO_ind[1] + shift > max_MO_index):
            w = True
            
        if w == True:
            warning = True
        else:
            valid_labels.append((acronym,offset))
    
    if warning:
        print(f"Warning: some labels are invalid for {log_file}. Labels kept: {valid_labels}")
        
    MO_labels = []
    MO_indexes = []
    
    if len(HO_ind) == 2:
        for i in range(2):
            spin = ['alpha', 'beta'][i]
            
            spin_labels = []
            spin_indexes = []
            for (acronym, offset) in valid_labels:
                spin_labels.append(f"{format_MO_label(acronym, offset)}_{spin}")
                index = HO_ind[i] + offset
                if acronym == "lumo":
                    index += 1
                spin_indexes.append(index)
            
            MO_labels.append(spin_labels)
            MO_indexes.append(spin_indexes)
    else:
        spin_labels = []
        spin_indexes = []
        
        for (acronym, offset) in valid_labels:
            spin_labels.append(format_MO_label(acronym, offset))
            index = HO_ind[0] + offset
            if acronym == "lumo":
                index += 1
            spin_indexes.append(index)
            
        MO_labels.append(spin_labels)
        MO_indexes.append(spin_indexes)
        
    return MO_labels, MO_indexes


def extract_simple_data(list_data_models: List[LogData], ref_data:LogData, computed_data: ComputedData):
    """Copy the data of the parsed models into ComputedData (one value per model).

    Molecule identity and atomic charges are taken from the reference log (YAML
    ``reference: true``), which is not necessarily the model used for the grids.

    Parameters
    ----------
    list_data_models : list of LogData
    ref_data : LogData
        Reference model.
    computed_data : ComputedData
        Filled in place.
    """
    
    # Extract simple data from the reference logfile
    # Identity of the molecule, once, from the last geometry and the charge of the reference
    # (until 28/11/2026 Open Babel gave it for every step, without the charge of an ion)
    ref_coords = np.asarray(ref_data.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3)
    ids = molecule_graph.identifiers(ref_data.molecule.atoms_Z, ref_coords, ref_data.molecule.charge)
    computed_data.molecule.monoisotopic_mass = ids.monoisotopic_mass
    computed_data.molecule.inchi = ids.inchi
    computed_data.molecule.smi = ids.smiles
    computed_data.molecule.identifiers_note = ids.note
    computed_data.molecule.formula = ref_data.molecule.formula
    computed_data.comp_details.general.package = ref_data.comp_details.general.package
    computed_data.results.wavefunction.Mulliken_partial_charges = ref_data.results.wavefunction.Mulliken_partial_charges
    computed_data.results.wavefunction.Hirshfeld_partial_charges = ref_data.results.wavefunction.Hirshfeld_partial_charges
    computed_data.results.wavefunction.CM5_partial_charges = ref_data.results.wavefunction.CM5_partial_charges
    
    # Exctract simple data from each logfile
    for i,log in enumerate(list_data_models):
        # Extract metadata
        computed_data.metadata.log_files[i] = log.metadata.log_file
        # Index of the YAML logfile entry (a log file may give several steps/models)
        computed_data.metadata.config_indexes[i] = log.metadata.config_idx
        
        # Extract Molecule Data
        computed_data.molecule.charges[i] = log.molecule.charge
        computed_data.molecule.multiplicity[i] = log.molecule.multiplicity
        computed_data.molecule.atoms_Z[i] = log.molecule.atoms_Z
        computed_data.molecule.connectivity.atom_pairs[i] = log.molecule.connectivity.atom_pairs
        
        # Extract General Computational Details
        computed_data.comp_details.general.job_type[i] = log.comp_details.general.job_type
        computed_data.comp_details.general.package_version[i] = log.comp_details.general.package_version
        computed_data.comp_details.general.last_theory[i] = log.comp_details.general.last_theory
        computed_data.comp_details.general.functional[i] = log.comp_details.general.functional
        computed_data.comp_details.general.dispersion[i] = log.comp_details.general.dispersion
        computed_data.comp_details.general.basis_set_name[i] = log.comp_details.general.basis_set_name
        computed_data.comp_details.general.basis_set_size[i] = log.comp_details.general.basis_set_size
        computed_data.comp_details.general.is_closed_shell[i] = log.comp_details.general.is_closed_shell
        computed_data.comp_details.general.integration_grid[i] = log.comp_details.general.integration_grid
        computed_data.comp_details.general.solvent[i] = log.comp_details.general.solvent
        computed_data.comp_details.general.scf_targets[i] = log.comp_details.general.scf_targets
        
        # Extract Geometry Computational Details
        computed_data.comp_details.geometry.geometric_targets[i] = log.comp_details.geometry.geometric_targets
        
        # Extract Frequency Computational Details
        computed_data.comp_details.freq.temperature[i] = log.comp_details.freq.temperature
        computed_data.comp_details.freq.anharmonicity[i] = log.comp_details.freq.anharmonicity
    
        # Extract Excited States Computational Details
        computed_data.comp_details.excited_states.nb_et_states[i] = log.comp_details.excited_states.nb_et_states
        
        # Extract Geometry Results
        computed_data.results.geometry.elements_3D_coords[i] = log.results.geometry.elements_3D_coords
        computed_data.results.geometry.geometric_values[i] = log.results.geometry.geometric_values
        computed_data.results.geometry.nuclear_repulsion_energy_from_xyz[i] = log.results.geometry.nuclear_repulsion_energy_from_xyz
        computed_data.results.geometry.OPT_DONE[i] = log.results.geometry.OPT_DONE

        # Extract Frequency Results
        computed_data.results.freq.vibrational_int[i] = log.results.freq.vibrational_int
        computed_data.results.freq.vibrational_freq[i] = log.results.freq.vibrational_freq
        computed_data.results.freq.vibrational_sym[i] = log.results.freq.vibrational_sym
        computed_data.results.freq.zero_point_energy[i] = log.results.freq.zero_point_energy
        computed_data.results.freq.electronic_thermal_energy[i] = log.results.freq.electronic_thermal_energy
        computed_data.results.freq.enthalpy[i] = log.results.freq.enthalpy
        computed_data.results.freq.free_energy[i] = log.results.freq.free_energy
        computed_data.results.freq.entropy[i] = log.results.freq.entropy
        
        # Extract Excited States Results
        computed_data.results.excited_states.et_sym[i] = log.results.excited_states.et_sym
        computed_data.results.excited_states.et_s2[i] = log.results.excited_states.et_s2
        computed_data.results.excited_states.et_eldips[i] = log.results.excited_states.et_eldips
        computed_data.results.excited_states.et_veldips[i] = log.results.excited_states.et_veldips
        computed_data.results.excited_states.et_magdips[i] = log.results.excited_states.et_magdips
        
        computed_data.results.excited_states.et_energies[i] = normalize_et_energies_format(log.results.excited_states.et_energies)
        computed_data.results.excited_states.et_oscs[i] = log.results.excited_states.et_oscs
        computed_data.results.excited_states.et_rot[i] = log.results.excited_states.et_rot
        computed_data.results.excited_states.et_transitions[i] = log.results.excited_states.et_transitions
        computed_data.results.excited_states.et_deexcitations[i] = log.results.excited_states.et_deexcitations
        computed_data.results.excited_states.soc[i] = log.results.excited_states.soc
        
        # Extract Wavefunction Results
        computed_data.results.wavefunction.total_molecular_energy[i] = log.results.wavefunction.total_molecular_energy
        computed_data.results.wavefunction.total_energy_method[i] = log.results.wavefunction.total_energy_method
        computed_data.results.wavefunction.homo_indexes[i] = log.results.wavefunction.homo_indexes
        computed_data.results.wavefunction.MO_energies[i] = log.results.wavefunction.MO_energies
        computed_data.results.wavefunction.moments[i] = log.results.wavefunction.moments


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
    print("\n=================================================================")
    print(" Compute : Computing Molecule Representations")
    print("=================================================================")
    
    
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
        print(f"Same molecule topology for : {sources}")
        


def compute_all_MO_labels_and_indexes(computed_data: ComputedData, list_data_models: List[LogData], config: Config):
    """Labels and indexes of the requested orbitals for every model."""
    print("\n=================================================================")
    print(" Compute : Computing MO Labels and Indexes")
    print("=================================================================")
    
    for i,log in enumerate(list_data_models):
        log_file = log.metadata.log_file
        
        # Compute MO_lables and MO_index if the required data is available
        # Otherwise MO_lables and MO_indexes both set to None
        MO_labels, MO_indexes = compute_MO_labels_and_indexes(log, config, log_file)
        
        computed_data.derived.wavefunction.MO_analysis.MO_labels[i] = MO_labels
        computed_data.derived.wavefunction.MO_analysis.MO_indexes[i] = MO_indexes
        
        if (
            MO_labels is not None
            and MO_indexes is not None
        ):
            print(f"MO Labels and MO Indexes done for {log_file}")


# Orbitals closer than this in energy (eV) are degenerate (the programs print 5 decimals in
# hartree, 3e-4 eV)
DEGENERATE_EV = 0.01


def degenerate_partners(energies, index, tol=DEGENERATE_EV):
    """Indexes of the other orbitals degenerate with orbital index (energies of one spin, eV)."""
    if energies is None or index is None or not 0 <= index < len(energies):
        return []
    return [k for k in range(len(energies)) if k != index and abs(energies[k] - energies[index]) < tol]


def show_degenerate_pairs(voxels, indexes, energies, X, Y, Z, direction, centre, grid_of):
    """Pictures of degenerate pairs of orbitals seen alike from the first point of view.

    Any combination of two degenerate orbitals is as valid as the pair given by the program,
    which is arbitrary (ORCA) or follows the axes of its frame (Gaussian). Seen from the side,
    one orbital of the pi pair of O2 was in the picture plane and the other pointed at the
    camera (two balls over the atoms, 26/11/2026). Each requested orbital of a degenerate pair
    is replaced by the combination cos t phi_i + sin t phi_j whose extent along the view,
    Q = sum phi^2 (d.(r - c))^2, equals that of its partner: for a pi pair seen from the side,
    two orbitals at 45 degrees to the view, both showing their lobes. The partner, when not
    requested, is computed by grid_of(index). Groups of three or more degenerate orbitals are
    left as they are.

    voxels: array (n, nx, ny, nz), the grids of indexes (modified in place); energies: of this
    spin (eV); X, Y, Z: grid (bohr); direction: unit vector to the camera; centre: bohr.
    Returns the pairs rotated, as (index, partner)."""
    d = np.asarray(direction, dtype=float)
    depth2 = (d[0] * (X - centre[0]) + d[1] * (Y - centre[1]) + d[2] * (Z - centre[2])) ** 2
    done, rotated = set(), []
    for pos, i in enumerate(indexes):
        partners = degenerate_partners(energies, i)
        if len(partners) != 1 or i in done:
            continue
        j = partners[0]
        phi_i = voxels[pos]
        phi_j = voxels[indexes.index(j)] if j in indexes else np.asarray(grid_of(j))
        q11, q22 = np.sum(phi_i ** 2 * depth2), np.sum(phi_j ** 2 * depth2)
        q12 = np.sum(phi_i * phi_j * depth2)
        t = 0.5 * np.arctan2(q22 - q11, 2 * q12) if abs(q22 - q11) + abs(q12) > 0 else 0.0
        # the rotation closest to the original pair (|t| <= 45 degrees)
        t = (t + np.pi / 4) % (np.pi / 2) - np.pi / 4
        c, s_ = np.cos(t), np.sin(t)
        new_i, new_j = c * phi_i + s_ * phi_j, -s_ * phi_i + c * phi_j
        voxels[pos] = new_i
        if j in indexes:
            voxels[indexes.index(j)] = new_j
        done.update((i, j))
        rotated.append((i, j))
    return rotated


def _view_and_centre(ref_data):
    """First camera direction, centre (bohr) and vertical of the picture of the reference
    (camera.choose_views)."""
    from quchemreport.utility_services import camera
    coords = np.asarray(ref_data.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3)
    view = camera.choose_views(coords, ref_data.molecule.atoms_Z, ref_data.molecule.connectivity.atom_pairs)[0]
    return view.direction, coords.mean(axis=0) / ANGSTROM_PER_BOHR, view.up



def add_dissymmetry(tdm, et_rot, k):
    """Dissymmetry factor g = 4 R(length) / D of state k (chiroptics.dissymmetry_factor), stored
    in its transition dipole dict as "dissymmetry" when the molecule is chiral (magnetic dipole
    drawn); None without a rotatory strength. Computed by the report until 30/11/2026 (review
    step 4d: every number is computed in data_enrichment)."""
    if tdm is None or tdm.get("magnetic") is None:
        return
    r_length = et_rot[k] if et_rot is not None and k < len(et_rot) else None
    tdm["dissymmetry"] = dissymmetry_factor(r_length, tdm["dipole"])


def compute_velocity_rotatory_strengths(computed_data: ComputedData):
    """Rotatory strengths in the velocity gauge of every log (chiroptics.rotatory_strengths_velocity),
    shown next to R(length) in the transitions tables and used for the sign warning of g.
    Computed by the report until 30/11/2026 (review step 4d)."""
    es = computed_data.results.excited_states
    for log_idx in range(len(es.et_energies)):
        computed_data.derived.excited_states.rotatory_strengths_velocity[log_idx] = rotatory_strengths_velocity(
            es.et_energies[log_idx], es.et_veldips[log_idx], es.et_magdips[log_idx])


def compute_MO_diagrams(computed_data: ComputedData, ref_data: LogData, nproc, step):
    """Grids of the requested orbitals of the reference (one set per spin if unrestricted).

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model used for the grids (skipped with a warning when None).
    nproc : int
    step : float
        Grid step (bohr).
    """
    if ref_data is None:
        print("Warning: MO diagrams skipped: no log file with MO coefficients for the reference.")
        return
    ref_id = computed_data.metadata.ref_log_file_idx
    HO_ind = ref_data.results.wavefunction.homo_indexes
    MO_indexes = computed_data.derived.wavefunction.MO_analysis.MO_indexes[ref_id]
    MO_labels = computed_data.derived.wavefunction.MO_analysis.MO_labels[ref_id]
    
    # Skip if data missing
    if (
        HO_ind == None
        or MO_indexes == None
        or MO_labels == None
    ):
        return
    
    print("\n=================================================================")
    print(" Compute : Computing MO Diagrams")
    print("=================================================================")

    if len(HO_ind) == 2:
        print("Unrestricted calculation detected")
        
        for i in range(2):
            spin = ['alpha', 'beta'][i]
            
            MO_list = MO_indexes[i]
            discretized_MO_voxels, grid_X, grid_Y, grid_Z = calc_orb.MO(ref_data, MO_list, spin, grid_step=step, nproc=nproc)
            direction, centre, _ = _view_and_centre(ref_data)
            show_degenerate_pairs(discretized_MO_voxels, list(MO_list), ref_data.results.wavefunction.MO_energies[i],
                                  grid_X, grid_Y, grid_Z, direction, centre,
                                  lambda k, spin=spin: calc_orb.MO(ref_data, [k], spin, grid_step=step, nproc=nproc)[0][0])
            
            setattr(
                computed_data.derived.wavefunction.MO_analysis.MO_diagrams,
                spin,
                MODiagramsComputedData(
                    spin,
                    MO_labels[i],
                    discretized_MO_voxels,
                    grid_X,
                    grid_Y,
                    grid_Z
                )
            )
        
    else:
        
            MO_labels = MO_labels[0]
            # MO_list = MO_indexes[0]
            discretized_MO_voxels, grid_X, grid_Y, grid_Z = calc_orb.MO(ref_data, MO_labels, spin="none", grid_step=step, nproc=nproc)
            direction, centre, _ = _view_and_centre(ref_data)
            show_degenerate_pairs(discretized_MO_voxels, list(MO_indexes[0]), ref_data.results.wavefunction.MO_energies[0],
                                  grid_X, grid_Y, grid_Z, direction, centre,
                                  lambda k: calc_orb.MO(ref_data, [k], spin="none", grid_step=step, nproc=nproc)[0][0])
            
            computed_data.derived.wavefunction.MO_analysis.MO_diagrams.restricted = MODiagramsComputedData(
                "restricted",
                MO_labels,
                discretized_MO_voxels,
                grid_X,
                grid_Y,
                grid_Z
            )

def compute_MEP_worker_direct(ref_data, nproc, step):
    """Compute the MEP in the current process; None on MemoryError."""
    try:
        rho, MEP, grid_X, grid_Y, grid_Z, precomputed_rho_opt = calc_orb.Potential(ref_data, grid_step=step, nproc=nproc)
        return rho, MEP, grid_X, grid_Y, grid_Z, precomputed_rho_opt
    except MemoryError:
        return None

def compute_MEP_maps(computed_data, ref_data, nproc, step):
    
    """Molecular electrostatic potential of the reference and its extrema on the surface.

    The MEP grid (calc_orb.Potential) is stored with the density; its local minima and
    maxima on the 0.001 e-/bohr3 density isosurface (mep_surface) and the half-width of
    the colour scale of the picture, which depends on the charge, are stored too. A MEP that
    cannot be computed (missing data, electron count inconsistent with an ECP, memory) is
    skipped with a warning.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model used for the grids.
    nproc : int
    step : float
        Grid step (bohr).

    Returns
    -------
    precomputed_rho_opt : numpy.ndarray or None
        Raw density of the reference on the grid, reused by the Fukui functions.
    """
    print("\n=================================================================")
    print(" Compute : Computing MEP Maps")
    print("=================================================================")
    
    if ref_data is None:
        print("Warning: MEP map skipped: no log file with MO coefficients for the reference.")
        return None
    problem = calc_orb.electron_count_error(ref_data)
    if problem:
        print(f"Warning: MEP map skipped: {problem}.")
        return None
    
    
    # The MEP runs in the current process. From 06/09/2025 to 29/11/2026 the code also had a
    # second path, switched off (USE_MULTIPROCESSING = False) and never used: the MEP ran in a
    # child process (multiprocessing), so that a computation killed by the operating system for
    # lack of memory (signal 9, which no try/except can catch) would only skip the MEP instead
    # of stopping the whole report. It was removed (review point 2.2) because it was never run
    # or tested and it read the result queue twice, so it would have lost the result. If
    # memory kills come back, rewrite that idea and test it on a case that really runs out.
    try:
        result = compute_MEP_worker_direct(ref_data, nproc, step)
        if result is None:
            print("MemoryError (direct mode)")
            return None
        rho, MEP, grid_X, grid_Y, grid_Z, precomputed_rho_opt = result
    except Exception as e:
        print(f"Error during MEP computation: {e}")
        return None

    # Assign results
    computed_data.derived.wavefunction.MEP_maps.rho_voxels = rho
    computed_data.derived.wavefunction.MEP_maps.MEP_voxels = MEP
    computed_data.derived.wavefunction.MEP_maps.grid_X = grid_X
    computed_data.derived.wavefunction.MEP_maps.grid_Y = grid_Y
    computed_data.derived.wavefunction.MEP_maps.grid_Z = grid_Z

    # Isovalue of the surface the MEP is drawn on, stored before the extrema so that the caption
    # gives it even if they fail (review finding 1.13)
    computed_data.derived.wavefunction.MEP_maps.surface_isovalue = mep_surface.MEP_SURFACE_ISOVALUE
    # Minima and maxima of the MEP on the molecular surface (pictures and table of the report)
    try:
        coords = np.asarray(ref_data.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3) / ANGSTROM_PER_BOHR
        computed_data.derived.wavefunction.MEP_maps.color_range = mep_surface.color_range(ref_data.molecule.charge or 0)
        extrema = mep_surface.mep_surface_extrema(rho, MEP, grid_X, grid_Y, grid_Z, coords,
                                                  atoms_Z=list(ref_data.molecule.atoms_Z or []) or None)
        computed_data.derived.wavefunction.MEP_maps.surface_extrema = mep_surface.merge_rings(
            extrema, coords, _view_and_centre(ref_data)[2])
    except Exception as e:
        print(f"Warning: MEP surface extrema skipped: {e}")

    # Raw (non-renormalized) reference density, reused by the Fukui functions
    return precomputed_rho_opt



def compute_population_analysis_indices(computed_data: ComputedData):

    """Atoms whose charge deviates from the mean by more than one standard deviation.

    Done for each available charge model (Mulliken, Hirshfeld, CM5) of the reference; the
    atoms kept are the union over the models. Means and standard deviations are stored for
    the report.
    """
    charges_dict = {
        'Mulliken': computed_data.results.wavefunction.Mulliken_partial_charges,
        'Hirshfeld': computed_data.results.wavefunction.Hirshfeld_partial_charges,
        'CM5': computed_data.results.wavefunction.CM5_partial_charges,
    }

    means = {'Mulliken': None, 'Hirshfeld': None, 'CM5': None}
    stds = {'Mulliken': None, 'Hirshfeld': None, 'CM5': None}
    all_indices = set()

    for method, values in charges_dict.items():
        if not values:
            continue

        data = np.array(values)
        mean = np.mean(data)
        std = np.std(data)

        means[method] = mean
        stds[method] = std
        thres_max = mean + std
        thres_min = mean - std
        
        indices = {i for i, val in enumerate(data) if val < thres_min or val > thres_max}
        all_indices.update(indices)

    derived_pop_analysis = computed_data.derived.wavefunction.pop_analysis
    derived_pop_analysis.Mulliken_mean = means['Mulliken']
    derived_pop_analysis.Mulliken_std = stds['Mulliken']
    derived_pop_analysis.Hirshfeld_mean = means['Hirshfeld']
    derived_pop_analysis.Hirshfeld_std = stds['Hirshfeld']
    derived_pop_analysis.CM5_partial_mean = means['CM5']
    derived_pop_analysis.CM5_partial_std = stds['CM5']
    derived_pop_analysis.indices = sorted(all_indices)


def compute_CDFT_global_indices(computed_data: ComputedData, ref_data: LogData, log_SP_plus: LogData, log_SP_minus: LogData):
    
    """Conceptual DFT global indices and condensed Fukui functions of the reference.

    Electron affinity A, ionization potential I, electronegativity, hardness,
    electrophilicity and DeltaN, from the energies of the reference and of the single
    points with one more and one electron less, and condensed Fukui functions from their
    Mulliken and Hirshfeld charges (calc_orb.CDFT_Indices). Values that cannot be computed
    are None.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData
        Reference log.
    log_SP_plus : LogData or None
        Single point with one more electron (N+1).
    log_SP_minus : LogData or None
        Single point with one electron less (N-1).
    """
    print("\n=================================================================")
    print(" Compute : Computing CDFT Global Indices")
    print("=================================================================")

    # Compute the CDFT Indices for SP Plus, Minus and Dual if the data is available 
    # Corresponding values are set to None if the necessary data are
    # not available inside calc_orb.CDFT_Indices to compute them
    A, I, Khi, Eta, Omega, DeltaN, fplus_lambda_mulliken, fminus_lambda_mulliken, \
        fdual_lambda_mulliken, fplus_lambda_hirshfeld, fminus_lambda_hirshfeld, \
        fdual_lambda_hirshfeld = calc_orb.CDFT_Indices(ref_data, log_SP_plus, log_SP_minus)
    
    computed_data.results.wavefunction.A = A
    computed_data.results.wavefunction.I = I
    computed_data.results.wavefunction.Khi = Khi
    computed_data.results.wavefunction.Eta = Eta
    computed_data.results.wavefunction.Omega = Omega
    computed_data.results.wavefunction.DeltaN = DeltaN
    
    computed_data.results.wavefunction.fplus_lambda_mulliken = fplus_lambda_mulliken.tolist() if fplus_lambda_mulliken is not None else None
    computed_data.results.wavefunction.fminus_lambda_mulliken = fminus_lambda_mulliken.tolist() if fminus_lambda_mulliken is not None else None
    computed_data.results.wavefunction.fdual_lambda_mulliken = fdual_lambda_mulliken.tolist() if fdual_lambda_mulliken is not None else None
    computed_data.results.wavefunction.fplus_lambda_hirshfeld = fplus_lambda_hirshfeld.tolist() if fplus_lambda_hirshfeld is not None else None
    computed_data.results.wavefunction.fminus_lambda_hirshfeld = fminus_lambda_hirshfeld.tolist() if fminus_lambda_hirshfeld is not None else None
    computed_data.results.wavefunction.fdual_lambda_hirshfeld = fdual_lambda_hirshfeld.tolist() if fdual_lambda_hirshfeld is not None else None


def compute_fukui_functions(computed_data: ComputedData, ref_data: LogData, log_SP_plus: LogData,
                            log_SP_minus: LogData, step: float, precomputed_rho_opt: np.ndarray | None = None,
                            *, nproc: int) -> None:
    
    """Grids of the Fukui functions f+ (from SP plus), f- (from SP minus) and of the dual
    descriptor (when both exist).

    The single points must be at the geometry of the reference; the density of the
    reference computed for the MEP is reused when given.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model used for the grids.
    log_SP_plus, log_SP_minus : LogData or None
        Single points with N+1 and N-1 electrons.
    step : float
    precomputed_rho_opt : numpy.ndarray, optional
        Density of the reference on the same grid.
    nproc : int
        Threads of the grid computations (settings.Settings.nproc).
    """
    print("\n=================================================================")
    print(" Compute : Computing Fukui Functions")
    print("=================================================================")
    
    if ref_data is None:
        print("Warning: Fukui functions skipped: no log file with MO coefficients for the reference.")
        return
    for model in (ref_data, log_SP_plus, log_SP_minus):
        problem = calc_orb.electron_count_error(model) if model is not None else None
        if problem:
            print(f"Warning: Fukui functions skipped ({model.metadata.log_file}): {problem}.")
            return

    # The density of an ion is computed at its own coordinates on the grid of the reference:
    # a single point in another orientation (ORCA keeps the input orientation) gives a wrong
    # Fukui function, which the quality checks do not see (the nuclear repulsion does not
    # change with a rotation). H2CO cation rotated by 90 degrees: f- still integrates to one
    # electron, but its extrema are +-102 instead of +-0.3 e/bohr^3 (review finding 1.5,
    # 28/11/2026, tests/test_fukui_orientation.py). Energies and atomic charges do not depend
    # on the orientation: the CDFT indices and condensed Fukui functions are kept.
    if log_SP_plus is not None and not same_geometry(ref_data, log_SP_plus):
        print(f"Warning: Fukui function f+ skipped: {log_SP_plus.metadata.log_file} is not at the geometry "
              "and orientation of the reference.")
        log_SP_plus = None
    if log_SP_minus is not None and not same_geometry(ref_data, log_SP_minus):
        print(f"Warning: Fukui function f- skipped: {log_SP_minus.metadata.log_file} is not at the geometry "
              "and orientation of the reference.")
        log_SP_minus = None

    precomp_rho_opt = precomputed_rho_opt
    
    # Fukui dicretization for SP Plus if available
    if log_SP_plus is not None:
        print("\n-----------------------------------------------------------------")
        print(" Compute : Computing Fukui Functions : SP Plus")
        print("-----------------------------------------------------------------")
        
        rho_voxels_SPp, grid_X_spp, grid_Y_spp, grid_Z_spp, precomp_rho_opt = calc_orb.Fukui(
            ref_data,
            log_SP_plus,
            label=None,
            grid_step=step,
            nproc=nproc,
            precomputed_rho_opt=precomp_rho_opt
        )
        computed_data.derived.reactivity.fukui_functions.SP_plus = FukuiData(
            rho_voxels_SPp,
            grid_X_spp,
            grid_Y_spp,
            grid_Z_spp
        )
    
    # Fukui dicretization for SP Minus if available
    if log_SP_minus is not None:
        print("\n-----------------------------------------------------------------")
        print(" Compute : Computing Fukui Functions : SP Minus")
        print("-----------------------------------------------------------------")
        
        rho_voxels_SPm, grid_X_spm, grid_Y_spm, grid_Z_spm, precomp_rho_opt = calc_orb.Fukui(
            ref_data,
            log_SP_minus,
            label=None,
            grid_step=step,
            nproc=nproc,
            precomputed_rho_opt=precomp_rho_opt
        )
        computed_data.derived.reactivity.fukui_functions.SP_minus = FukuiData(
            rho_voxels_SPm,
            grid_X_spm,
            grid_Y_spm,
            grid_Z_spm
        )
    
    # Fukui dicretization for Dual if available
    if (
        log_SP_plus is not None
        and log_SP_minus is not None
    ):
        print("\n-----------------------------------------------------------------")
        print(" Compute : Computing Fukui Functions : Dual")
        print("-----------------------------------------------------------------")
        
        rho_voxels_dual, grid_X_dual, grid_Y_dual, grid_Z_dual = calc_orb.Fdual(ref_data,  rho_voxels_SPp, rho_voxels_SPm, grid_step=step)
        computed_data.derived.reactivity.fukui_functions.dual = FukuiData(
            rho_voxels_dual,
            grid_X_dual,
            grid_Y_dual,
            grid_Z_dual
        )


def ion_single_point(list_data_models: List[LogData], charges: List[int], charge: int,
                     reference: LogData) -> Optional[LogData]:
    """Log of the ion of a given charge for the CDFT indices and the Fukui functions.

    The conceptual DFT quantities are vertical: the ion at the geometry of the reference, in
    its medium. With several logs of that charge (an optimization of the ion next to its single
    point, the ion in the gas phase and in a solvent...), they are ranked, the YAML order
    breaking the ties:

    1. same geometry and orientation as the reference (geometry.same_geometry), same medium
       (implicit solvent or gas phase, scanlog.solvent_description);
    2. same geometry and orientation, another medium: taken with a warning;
    3. another geometry (only when quality_control.checks.nuclear_repulsion is off).

    The geometry comes first (Thomas Cauchy, 04/12/2026: the same geometry and the same
    orientation matter most; the Fukui grids need both, review finding 1.5). Another medium
    only happens when quality_control.checks.solvent is off; the warning keeps it visible.

    History: before 28/11/2026 the first log of that charge was taken silently (finding 1.5);
    until 04/12/2026 the medium was not looked at, so with a gas-phase reference and the
    cation both in the gas phase and in water, the first one in the YAML file was taken:
    I = 7.129 or 10.663 eV (Gaussian 09 SMD), 7.352 or 10.700 eV (ORCA 6.1 CPCM) for the same
    files (formaldehyde, docs/decisions/2026-12-04-solvent-consistency.md).

    Parameters
    ----------
    list_data_models : list of LogData
    charges : list of int
        Charge of each model (ValidatedData.charges).
    charge : int
    reference : LogData

    Returns
    -------
    LogData or None
    """
    candidates = [i for i, c in enumerate(charges) if c == charge and i < len(list_data_models)]
    if not candidates:
        return None
    medium = reference.comp_details.general.solvent

    def rank(i: int) -> tuple:
        """(other geometry, other medium): False first, so the best candidate is the smallest."""
        model = list_data_models[i]
        return (not same_geometry(reference, model), model.comp_details.general.solvent != medium)

    best = min(candidates, key=rank)      # min keeps the first of equal ranks: YAML order
    chosen = list_data_models[best]
    other_geometry, other_medium = rank(best)
    chosen_medium = chosen.comp_details.general.solvent
    if len(candidates) > 1:
        print(f"Note: {len(candidates)} logs have the charge {charge}; {chosen.metadata.log_file} "
              f"({chosen_medium}) is used for the CDFT indices and Fukui functions"
              + (" (none at the geometry of the reference)." if other_geometry else " (at the geometry of the reference)."))
    if other_medium:
        print(f"Warning: the ion of charge {charge}, {chosen.metadata.log_file}, is in another medium "
              f"({chosen_medium}) than the reference ({medium}): the CDFT indices and Fukui functions mix "
              "the two media (quality_control.checks.solvent: false).")
    return chosen


def compute_reactivity(computed_data: ComputedData, validated_data: ValidatedData, ref_data: LogData,
                       list_data_models: List[LogData], compute_flags: ComputeFlags, step: float,
                       precomputed_rho_opt: np.ndarray | None = None, *, nproc: int) -> None:
    """Conceptual DFT indices and Fukui functions, when requested.

    The single points are found by their charge: SP plus has the charge of the reference
    minus one (one more electron), SP minus the charge plus one.

    Parameters
    ----------
    computed_data : ComputedData
    validated_data : ValidatedData
    ref_data : LogData or None
        Model used for the grids.
    list_data_models : list of LogData
    compute_flags : ComputeFlags
    step : float
    precomputed_rho_opt : numpy.ndarray, optional
    nproc : int
        Threads of the grid computations (settings.Settings.nproc).
    """
    # Skip if doing neither CDFT Indices or Fukui Funcions
    if (
        compute_flags.compute_CDFT_global_indices == False
        and compute_flags.compute_fukui_functions == False
    ):
        return
    
    charge_ref = validated_data.charge_ref
    charges = validated_data.charges
    
    charge_SPm = charge_ref + 1
    charge_SPp = charge_ref - 1
    ref_log = list_data_models[validated_data.ref_log_file_idx]
    log_SP_plus = ion_single_point(list_data_models, charges, charge_SPp, ref_log)
    log_SP_minus = ion_single_point(list_data_models, charges, charge_SPm, ref_log)

    # Compute CDFT global indices (energies and charges of the reference log itself)
    if compute_flags.compute_CDFT_global_indices:
        compute_CDFT_global_indices(computed_data, ref_log, log_SP_plus, log_SP_minus)

    # Compute Fukui Functions
    if compute_flags.compute_fukui_functions:
        compute_fukui_functions(computed_data, ref_data, log_SP_plus, log_SP_minus, step, precomputed_rho_opt=precomputed_rho_opt,
                                nproc=nproc)

def spectrum_fwhm(computed_data):
    """FWHM of the Gaussian bands of the spectra (cm-1): output.spectrum_fwhm, or the default
    of parameters.SPECTRUM_FWHM."""
    return computed_data.metadata.spectrum_fwhm or SPECTRUM_FWHM


def select_excited_states_indices(computed_data: ComputedData, log_idx, selection_mode="dominant_only", n=5, osc_threshold=0.1, rot_threshold=10, selection=None):
    """Indexes (0-based) of the excited states shown in the report.

    - ``"relevant"``: data_enrichment.state_selection, with the options of selection
      (config ExcitedStatesSelection: band_share, max_selected_states, states); the reasons
      are stored in derived.excited_states.selection_reasons;
    - ``"all_states"``: all the states;
    - ``"first_n"``: the first n states;
    - ``"dominant_only"``: the first five states, then the states with an oscillator
      strength above osc_threshold or a rotatory strength above rot_threshold (a missing
      criterion, e.g. no rotatory strengths in the log, is ignored).

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
        Model index.
    selection_mode : str, optional
    n : int, optional
    osc_threshold : float, optional
    rot_threshold : float, optional
        In 10^-40 erg.esu.cm.

    Returns
    -------
    list of int

    Raises
    ------
    ValueError
        Unknown selection mode.
    """
    
    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    oscs = computed_data.results.excited_states.et_oscs[log_idx]
    rots = computed_data.results.excited_states.et_rot[log_idx]
    
    if et_energies == None:
        return []
    # A missing criterion (e.g. no rotatory strengths in the log) is ignored
    # instead of discarding every state.
    oscs = oscs if isinstance(oscs, (list, tuple)) else []
    rots = rots if isinstance(rots, (list, tuple)) else []
    
    n_states = len(et_energies)

    if selection_mode == "relevant":
        options = dict(oscs=oscs if len(oscs) == n_states else None,
                       rots=rots if len(rots) == n_states else None,
                       soc=computed_data.results.excited_states.soc[log_idx],
                       fwhm=spectrum_fwhm(computed_data),
                       band_share=selection.band_share if selection else SELECTION_BAND_SHARE,
                       forced=selection.states if selection else ())
        cap = selection.max_selected_states if selection else SELECTION_MAX_STATES
        symmetries = computed_data.results.excited_states.et_sym[log_idx] or [""] * n_states
        reasons = state_selection.relevant_states(et_energies, symmetries, max_selected=cap, **options)
        dropped = state_selection.dropped_by_cap(et_energies, symmetries, reasons, **options)
        computed_data.derived.excited_states.selection_reasons[log_idx] = reasons
        computed_data.derived.excited_states.selection_dropped[log_idx] = dropped
        if dropped:
            print(f"Warning: selection of the excited states capped at {cap} (selection.max_selected_states): "
                  f"{len(dropped)} more state(s) left out.")
        return sorted(reasons)

    if selection_mode == "all_states":
        return list(range(n_states))
    
    elif selection_mode == "first_n":
        return list(range(min(n, n_states)))

    elif selection_mode == "dominant_only":
        selected = []

        for i in range(n_states):
            if i < 5:
                selected.append(i)
                continue

            osc_i = oscs[i] if i < len(oscs) else None
            try:
                if osc_i is not None and float(osc_i) > osc_threshold:
                    selected.append(i)
                    continue
            except (ValueError, TypeError):
                pass

            if i >= len(rots):
                continue
            rot_i = rots[i]
            if rot_i == "N/A":
                selected.append(i)
                continue
            try:
                if abs(float(rot_i)) > rot_threshold:
                    selected.append(i)
            except (ValueError, TypeError):
                pass

        return sorted(set(selected))
    
    else:
        raise ValueError(f"Unknown selection_mode: {selection_mode}")


def compute_es_Abso_and_CD_spectrum(computed_data: ComputedData, log_idx: int, do_abso: bool, do_cd: bool,
                                    range_cm: tuple[float, float] | None) -> None:
    """Absorption and CD spectra of one TD model (Gaussian broadening, output.spectrum_fwhm in cm-1).

    The range covers the transitions with 9000 cm-1 margins (5000 to 100000 cm-1). No
    spectrum is computed when all oscillator (or rotatory) strengths are zero.

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
    do_abso, do_cd : bool
    range_cm : (float, float) or None
        output.spectrum_range in cm-1 (settings.SpectrumSettings.range_cm), None: automatic.
    """
    if do_abso and do_cd:
        print("Calculating the UV absorption and CD spectrum.")
    elif do_abso:
        print("Calculating the UV absorption spectrum.")
    elif do_cd:
        print("Calculating the CD spectrum.")
    else:
        return

    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
    et_rotats = computed_data.results.excited_states.et_rot[log_idx]
    
    # Skip if no data
    if (
        et_energies is None
        or et_oscs is None
    ):
        return 
    
    # If all oscillators are 0, skip everything
    if et_oscs.count(0.0) == len(et_oscs):
        print("The oscillators strengths are always 0.0. The absorption spectrum won't be plotted.")
        return
    
    # If Rotational strength in calculation treat Circular Dichroism      
    if et_rotats == None:
        et_rotats = []

    if len(et_energies) == 0:
        return
    td_start, td_end, numpts = TD2UVvis.spectrum_grid(et_energies, spectrum_fwhm(computed_data), range_cm)

    # Calculating the Gaussian broadening based on wavenumbers
    heights = [TD2UVvis.absorption_heights(et_oscs, spectrum_fwhm(computed_data))]
    xvalues, abso_spectrum = TD2UVvis.GaussianSpectrum(td_start,td_end,numpts,et_energies,heights,spectrum_fwhm(computed_data))
    computed_data.derived.excited_states.xvalues[log_idx] = xvalues
    computed_data.derived.excited_states.abso_spectrum[log_idx] = abso_spectrum
    
    if (
        len(et_rotats) == 0 
        or et_rotats.count(0.0) == len(et_rotats)
    ):
        print("The rotational strengths are always 0.0. The circular dichroism spectrum won't be plotted.")
        return
    
    heights = TD2UVvis.CDheights(et_energies, et_rotats, spectrum_fwhm(computed_data))
    xvalues, CD_spectrum = TD2UVvis.GaussianSpectrum(td_start,td_end,numpts,et_energies,[heights], spectrum_fwhm(computed_data))
    computed_data.derived.excited_states.xvalues[log_idx] = xvalues
    computed_data.derived.excited_states.CD_spectrum[log_idx] = CD_spectrum


def compute_es_transitions_and_EDD(computed_data: ComputedData, ref_data: LogData, config: Config, log_idx, step, nproc, restart=False, verbose=False):
    """Electron density differences, charge-transfer indices and transition dipoles of the
    selected excited states of one TD model.

    The orbitals of the excitation amplitudes are put on the grid (calc_orb.TD), which
    gives for each selected state the density difference, the Tozer Lambda index, the
    charge-transfer distance d_CT and charge q_CT, and the dipoles drawn in the pictures
    (ground state, overlap, charge-transfer and electric transition dipoles). States
    without excitation amplitudes in the log are skipped with a warning.

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model whose orbitals are used (see _td_orbitals).
    config : Config
    log_idx : int
    step : float
    nproc : int
    restart, verbose : bool, optional
    """
    et_energies = computed_data.results.excited_states.et_energies[log_idx]
    et_oscs = computed_data.results.excited_states.et_oscs[log_idx]
    et_rotats = computed_data.results.excited_states.et_rot[log_idx]
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    moments = computed_data.results.wavefunction.moments[log_idx]
    et_magdips_raw = computed_data.results.excited_states.et_magdips[log_idx]
    et_eldips_raw = computed_data.results.excited_states.et_eldips[log_idx]
    
    # Skip if missing data
    if (
        et_energies is None
        or et_oscs is None
        or et_sym is None
    ):
        return

    # The selection needs only the energies and strengths: made before the grids, so that the
    # table of full and si reports shows the selected states even without MO coefficients
    # (review finding 1.3, 04/12/2026; it was made after calc_orb.TD before)
    selection = config.output.include.excited_states.selection
    selected_indices = select_excited_states_indices(computed_data, log_idx, selection_mode=selection.mode,
                                                     n=selection.first_n, selection=selection)
    computed_data.derived.excited_states.selected_indices[log_idx] = [int(k) for k in selected_indices]

    if ref_data is None:
        print("Warning: transitions and EDD skipped: no log file with MO coefficients for the reference.")
        return

    # The dipoles only give arrows of the (optional) dipole pictures: their absence
    # (e.g. ORCA read by a cclib without our transition dipole change, README) must not stop the EDD.
    if et_eldips_raw is None:
        print("Note: no electric transition dipoles in the log (e.g. ORCA): no ELDIP arrow.")
    if moments is None:
        print("Note: no ground state dipole moment in the log: no GSDIP arrow.")
    
    print("Calculating the electronic density differences.")
    
    if et_rotats is None:
        et_rotats = []
    if et_transitions is None:
        et_transitions = []

    # TOOD : TO REMOVE : N/A replace by None
    # computed_data.derived.excited_states.Tozer_lambda = ["N/A"] * len(et_energies)
    # computed_data.derived.excited_states.d_ct = ["N/A"]* len(et_energies) 
    # computed_data.derived.excited_states.q_ct = ["N/A"] * len(et_energies)
    # TODO : TO CHECK : NOT USED FOR NOW
    # computed_data.derived.excited_states.mu_ct = ["N/A"] * len(et_energies)
    # computed_data.derived.excited_states.e_barycenter = ["N/A"] * len(et_energies)
    # computed_data.derived.excited_states.hole_barycenter = ["N/A"] * len(et_energies)    
    
    
    ## Discretization of all MO used in the transitions
    TD_output = None
    grid_X = None
    grid_Y = None
    grid_Z = None
    missing = [k + 1 for k, t in enumerate(et_transitions) if len(t) == 0]
    if missing:
        print(f"Warning: no excitation amplitudes in the log for the state(s) {missing}: "
              "no EDD, Lambda, d_CT and q_CT for them.")
    # ORCA without TDA prints the weights of the excitations, not their coefficients: cclib
    # gives NaN, and calc_orb.TD returns no density for these states. Said since 04/12/2026
    # (review finding 1.3: the EDD were missing without a message).
    weights_only = [k + 1 for k, t in enumerate(et_transitions) if len(t) and all(np.isnan(c) for _, _, c in t)]
    if weights_only:
        print(f"Warning: the log gives the weights of the excitations without their coefficients for the "
              f"state(s) {weights_only} (ORCA without TDA): no EDD, Lambda, d_CT and q_CT for them.")
    try:
        TD_output, grid_X, grid_Y, grid_Z = calc_orb.TD(
            ref_data, et_transitions, grid_step=step, nproc=nproc, verbose=verbose,
            deexcitations=computed_data.results.excited_states.et_deexcitations[log_idx])
    except MemoryError :
        sys.stderr.write('\n\nERROR: Memory Exception during discretization of MO used in the transitions\n')
        et_transitions = []
    
    computed_data.derived.excited_states.TD_output[log_idx] = TD_output
    computed_data.derived.excited_states.grid_X[log_idx] = grid_X
    computed_data.derived.excited_states.grid_Y[log_idx] = grid_Y
    computed_data.derived.excited_states.grid_Z[log_idx] = grid_Z
    
    # Ground state dipole drawn from the origin of the moments: (end, start).
    # cclib: moments[0] = origin (bohr; 0 for Gaussian, centre of mass for ORCA),
    # moments[1] = dipole (Debye, drawn with 1 D = 1 bohr).
    gs_eldip = None
    if moments is not None and len(moments) > 1:
        gs_eldip = (np.array(moments[0]) + np.array(moments[1]), np.array(moments[0]))
    
    if (len(et_transitions)> 0):
    
        computed_data.derived.excited_states.Tozer_lambda[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.d_ct[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.q_ct[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.all_data_dip[log_idx] = [None] * len(et_transitions)
        computed_data.derived.excited_states.transition_dipoles[log_idx] = [None] * len(et_transitions)
        
        for k in selected_indices:
            if TD_output is None or TD_output[k] is None:
                continue
            
            # Transition density and dipole (charge density, phase of the log's dipole)
            eldip = et_eldips_raw[k] if et_eldips_raw is not None and k < len(et_eldips_raw) else None
            magdip = (et_magdips_raw[k] if et_magdips_raw is not None and k < len(et_magdips_raw)
                      and is_chiral(et_rotats) else None)
            tdm = transition_dipole(TD_output[k], eldip, et_sym[k], et_transitions[k], magdip)
            add_dissymmetry(tdm, computed_data.results.excited_states.et_rot[log_idx], k)
            computed_data.derived.excited_states.transition_dipoles[log_idx][k] = tdm

            print("Generating transition dipole for selected transition:", k+1)
            ct_dip = TD_output[k][2][3:]
            data_dip = {"GSDIP" : gs_eldip, "CTDIP" : ct_dip}
            if gs_eldip is None:
                del data_dip["GSDIP"]
            # Transition dipole drawn from the centre of the transition density (it does not
            # depend on the origin; the origin of the program, e.g. the centre of nuclear charge
            # of Gaussian, was near Br in HCFClBr, far from the transition)
            if tdm is not None and tdm["dipole"] is not None:
                data_dip["ELDIP"] = (tdm["centre"] + np.asarray(tdm["dipole"]), tdm["centre"])
        
            # The velocity-gauge transition dipoles are not drawn; they give R(velocity)
            # (rotatory_strengths_velocity). The magnetic one is drawn through transition_dipole.
            computed_data.derived.excited_states.all_data_dip[log_idx][k] = data_dip

            
            # Extract the calculated values of the tozer_lambda, d_CT, Q_CT
            computed_data.derived.excited_states.Tozer_lambda[log_idx][k] = TD_output[k][1]
            computed_data.derived.excited_states.d_ct[log_idx][k] = TD_output[k][2][0]
            computed_data.derived.excited_states.q_ct[log_idx][k] = TD_output[k][2][1]
            
            # TODO : TO CHECK : NOT USED FOR NOW
            # # Extract calculated values of Mu_CT and e- barycenter and hole barycenter
            # computed_data.derived.excited_states.mu_ct[log_idx][k] = TD_output[k][2][2]
            # computed_data.derived.excited_states.e_barycenter[log_idx][k] = TD_output[k][2][3].tolist()
            # computed_data.derived.excited_states.hole_barycenter[log_idx][k] = TD_output[k][2][4].tolist()
            
    print("Computing Excited States Transitions and EDD done")


def compute_nto_states(computed_data, log, ref_data, log_idx, config):
    """Natural transition orbital pairs of the selected states of one TD model.

    Only the NTO coefficients are built here (data_enrichment.nto); their grids are
    computed one pair at a time when the pictures are drawn. The NTO are skipped, with a
    warning, when the orbitals of ref_data are not those of the TD calculation (atoms,
    charge, multiplicity, geometry, functional, basis set, HOMO and orbital energies must
    match), since the amplitudes would then be applied to other orbitals.

    Parameters
    ----------
    computed_data : ComputedData
    log : LogData
        TD model.
    ref_data : LogData or None
        Model whose orbitals are used.
    log_idx : int
    config : Config
    """
    name = log.metadata.log_file
    if ref_data is None or not getattr(ref_data.metadata, "discretizable", False):
        print(f"Warning: NTO skipped for {name}: reference orbital coefficients and basis are required.")
        return
    ref_wf, td_wf = ref_data.results.wavefunction, log.results.wavefunction
    if not ref_wf.MO_coefs or not ref_wf.homo_indexes:
        print(f"Warning: NTO skipped for {name}: reference MO coefficients are missing.")
        return
    # Rotation, atom order, method, spin and orbital energies must be compatible.
    try:
        ref_xyz = np.asarray(ref_data.results.geometry.elements_3D_coords, dtype=float)
        td_xyz = np.asarray(log.results.geometry.elements_3D_coords, dtype=float)
        compatible = (ref_data.molecule.atoms_Z == log.molecule.atoms_Z
                      and ref_data.molecule.charge == log.molecule.charge
                      and ref_data.molecule.multiplicity == log.molecule.multiplicity
                      and ref_xyz.shape == td_xyz.shape and ref_xyz.size > 0
                      and np.allclose(ref_xyz, td_xyz, atol=SAME_GEOMETRY_ATOL, rtol=0))
        for attr in ("functional", "dispersion", "basis_set_md5"):
            a, b = getattr(ref_data.comp_details.general, attr), getattr(log.comp_details.general, attr)
            if a and b and a != b:
                compatible = False
        if td_wf.homo_indexes is not None and ref_wf.homo_indexes != td_wf.homo_indexes:
            compatible = False
        if ref_wf.MO_energies and td_wf.MO_energies:
            if len(ref_wf.MO_energies) != len(td_wf.MO_energies):
                compatible = False
            else:
                for a, b in zip(ref_wf.MO_energies, td_wf.MO_energies):
                    count = min(len(a), len(b))
                    if count and not np.allclose(a[:count], b[:count], atol=1e-3, rtol=0):
                        compatible = False
    except (TypeError, ValueError):
        compatible = False
    if not compatible:
        print(f"Warning: NTO skipped for {name}: TD and reference orbitals/geometries are incompatible.")
        return
    print(f"NTO for {name}: assuming the TD calculation uses the reference canonical orbitals in the same order and phases.")
    transitions = log.results.excited_states.et_transitions
    if not transitions:
        print(f"Warning: NTO skipped for {name}: no excitation amplitudes were parsed.")
        return
    # Same state selection as the transitions/EDD so that both sections cover the same states
    selection = config.output.include.excited_states.selection
    indices = [i for i in select_excited_states_indices(computed_data, log_idx,
                                                        selection_mode=selection.mode,
                                                        n=selection.first_n, selection=selection)
               if i < len(transitions)]
    options = config.output.include.excited_states.natural_transition_orbitals
    states = []
    for i in indices:
        try:
            pairs, norm = build_nto_pairs(transitions[i], ref_wf.MO_coefs, ref_wf.homo_indexes,
                                          options.max_pairs, options.min_weight)
            complete = norm >= X_NORM_COMPLETE_THRESHOLD
            states.append({"state": i + 1, "pairs": pairs, "x_norm": norm,
                           "n_amplitudes": len(transitions[i]), "complete": complete})
            if not complete:
                print(f"Warning: NTO for {name}, state {i + 1}: printed X amplitudes are incomplete "
                      f"(sum X^2 = {norm:.3f} < {X_NORM_COMPLETE_THRESHOLD}); weights and shapes are approximate.")
        except (ValueError, IndexError, TypeError) as exc:
            print(f"Warning: NTO skipped for {name}, state {i + 1}: {exc}")
    computed_data.derived.excited_states.nto_pairs[log_idx] = states
    computed_data.derived.excited_states.nto_reference = ref_data


def compute_excited_states(computed_data: ComputedData, list_data_models: List[LogData], ref_data: LogData,
                           config: Config, compute_flags: ComputeFlags, step: float, settings: Settings) -> None:
    
    """Spectra, transitions, density differences and NTO of every TD model (type td).

    Parameters
    ----------
    computed_data : ComputedData
    list_data_models : list of LogData
    ref_data : LogData or None
    config : Config
    compute_flags : ComputeFlags
    step : float
    settings : Settings
        Settings of the report: nproc, spectrum range.
    """
    do_abso = compute_flags.compute_es_Abso_spectrum
    do_CD = compute_flags.compute_es_CD_spectrum
    do_transitions_and_EDD = compute_flags.compute_es_transitions_and_EDD
    do_nto = compute_flags.compute_es_nto
    
    # Skip if no output enabled
    if (
        do_abso == False
        and do_CD == False
        and do_transitions_and_EDD == False
        and do_nto == False
    ):
        return
    
    print("\n=================================================================")
    print(" Compute : Computing Excited States")
    print("=================================================================")
    
    for log_idx,log in enumerate(list_data_models):
        log_file = log.metadata.log_file
        jobs = log.comp_details.general.job_type
        
        if 'td' not in jobs:
            continue

        orbitals = _td_orbitals(log, ref_data) if (do_nto or do_transitions_and_EDD) else ref_data

        if do_nto:
            compute_nto_states(computed_data, log, orbitals, log_idx, config)
        
        if (do_abso or do_CD):
            print("\n-----------------------------------------------------------------")
            print(" Compute : Computing Excited States : Absorption and CD Spectrum")
            print(f" (Source : {log_file})")
            print("-----------------------------------------------------------------")
            
            compute_es_Abso_and_CD_spectrum(computed_data, log_idx, do_abso, do_CD, settings.spectra.range_cm)
        
        if (do_transitions_and_EDD):
            print("\n-----------------------------------------------------------------")
            print(" Compute : Computing Excited States : Transition and EDD")
            print(f" (Source : {log_file})")
            print("-----------------------------------------------------------------")
            
            compute_es_transitions_and_EDD(computed_data, orbitals, config, log_idx, step, settings.nproc)


def _td_orbitals(log: LogData, ref_data: LogData):
    """Orbitals used for the EDD and NTO of a TD model.

    The excitation amplitudes refer to the orbitals of the TD calculation itself (ORCA
    redoes the SCF: other phases and slightly other energies than the reference), so the TD
    model is used when it has its orbitals at the geometry of the reference, orientation
    included (the pictures are drawn with the atoms of the reference); otherwise the
    reference.

    Returns
    -------
    LogData or None
    """
    if (ref_data is not None and log is not ref_data and _has_orbitals(log)
            and getattr(log.metadata, "discretizable", False) and same_geometry(ref_data, log)):
        print(f"EDD and NTO from the orbitals of {log.metadata.log_file}.")
        return log
    return ref_data


def compute_optimized_es_emi_and_CPL_spectrum(computed_data: ComputedData, log_idx: int, emi_state: int, do_emi: bool,
                                              do_CPL: bool, range_cm: tuple[float, float] | None) -> None:
    
    """Emission and CPL spectra of one optimized excited state model.

    The emitting state is ``excited_state_number`` of the YAML file; one Gaussian band is
    drawn at its energy, from its oscillator (emission) and rotatory (CPL) strengths.

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
    emi_state : int
        Emitting state (1-based).
    do_emi, do_CPL : bool
    range_cm : (float, float) or None
        output.spectrum_range in cm-1 (settings.SpectrumSettings.range_cm), None: automatic.
    """
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    
    # Skip if data is missing
    if (
        et_transitions is None
        or emi_state is None
    ):
        return
    
    emi_index = emi_state - 1
    if (
        emi_index < 0
        or emi_index >= len(et_transitions)
    ):
        print("Incoherent excited state optimization detected. Problem with root number")
        print(f"Emission state (user input) = {emi_state} ; expected to be within [1, {len(et_transitions)}]")
        return
    
    emi_energy = computed_data.results.excited_states.et_energies[log_idx][emi_index]
    emi_osc = computed_data.results.excited_states.et_oscs[log_idx][emi_index]
    et_rot = computed_data.results.excited_states.et_rot[log_idx]
    
    if et_rot is not None:
        emi_rotat = et_rot[emi_index]
    else:
        emi_rotat = 0.0

    td_start, td_end, numpts = TD2UVvis.spectrum_grid([emi_energy], spectrum_fwhm(computed_data), range_cm)
    
    if emi_osc == 0.0 :
        print("The oscillator strength is 0.0. The emission spectra won't be computed.")
    else:
        # Calculating the Gaussian broadening based on wavenumbers
        heights = [TD2UVvis.absorption_heights([emi_osc], spectrum_fwhm(computed_data))]
        xvalues, emi_spectrum = TD2UVvis.GaussianSpectrum(td_start,td_end,numpts,[emi_energy],heights,spectrum_fwhm(computed_data))
        computed_data.derived.optimized_excited_states.xvalues[log_idx] = xvalues
        computed_data.derived.optimized_excited_states.emi_spectrum[log_idx] = emi_spectrum
        print("Computing Emission Spectrum done")
    
    # If no Rotational strength in calculation, skip the CPL Spectrum
    if emi_rotat  == 0.0 :
        print("The rotational strength is 0.0. The emission circular dichroism spectra won't be computed.")
        return
    else:
        # Calculating the Gaussian broadening for the CPL Spectrum
        heights = TD2UVvis.CDheights([emi_energy], [emi_rotat], spectrum_fwhm(computed_data))
        xvalues, CPL_spectrum = TD2UVvis.GaussianSpectrum(td_start,td_end,numpts,[emi_energy],[heights], spectrum_fwhm(computed_data))
        computed_data.derived.optimized_excited_states.CPL_spectrum[log_idx] = CPL_spectrum
        computed_data.derived.optimized_excited_states.xvalues[log_idx] = xvalues
        print("Computing CPL Spectrum done")


def compute_phosphorescence(computed_data: ComputedData, log_idx: int, emi_state: int,
                            range_cm: tuple[float, float] | None) -> None:
    """Phosphorescence of an optimized triplet state from its spin-orbit coupled sublevels.

    Needs an ORCA excited state optimization of a triplet with ``dosoc true`` (type opt_es):
    at the optimized geometry, the three sublevels of the triplet (spin-orbit coupled states
    whose main component is that triplet) carry small oscillator strengths towards the ground
    state, which give the phosphorescence (vertical emission, one Gaussian band per sublevel).
    The radiative rate of each sublevel follows Strickler-Berg
    (units.RADIATIVE_RATE_PER_F_CM1_SQUARED); the sublevels,
    a fraction of cm-1 apart, are assumed in thermal equilibrium (room temperature), so the
    mean rate gives the radiative lifetime. Nothing is done when the emitting state is not a
    triplet or the log has no SOC data.

    Parameters
    ----------
    computed_data : ComputedData
    log_idx : int
        Model index (type opt_es).
    emi_state : int
        ``excited_state_number`` of the YAML file (1-based, among all the states of the log).
    range_cm : (float, float) or None
        output.spectrum_range in cm-1 (settings.SpectrumSettings.range_cm), None: automatic.
    """
    soc = computed_data.results.excited_states.soc[log_idx]
    et_sym = computed_data.results.excited_states.et_sym[log_idx]
    if soc is None or emi_state is None or not et_sym or not 0 < emi_state <= len(et_sym):
        return
    if spin_letter(et_sym[emi_state - 1]) != "T":
        return
    label = f"T{state_number(et_sym, emi_state - 1)}"
    sublevels = [{"energy": s["energy"], "fosc": s["fosc"],
                  "k_r": RADIATIVE_RATE_PER_F_CM1_SQUARED * s["fosc"] * s["energy"] ** 2}
                 for s in soc["states"][1:] if s["components"] and s["components"][0][1] == label]
    if not sublevels:
        print(f"Warning: no spin-orbit coupled sublevel of {label} found: no phosphorescence.")
        return
    k_mean = sum(s["k_r"] for s in sublevels) / len(sublevels)
    energies = [s["energy"] for s in sublevels]
    td_start, td_end, numpts = TD2UVvis.spectrum_grid(energies, spectrum_fwhm(computed_data), range_cm)
    heights = [TD2UVvis.absorption_heights([s["fosc"] for s in sublevels], spectrum_fwhm(computed_data))]
    xvalues, spectrum = TD2UVvis.GaussianSpectrum(td_start, td_end, numpts, energies, heights, spectrum_fwhm(computed_data))
    computed_data.derived.optimized_excited_states.phosphorescence[log_idx] = {
        "state": label, "sublevels": sublevels, "k_r": k_mean,
        "lifetime": 1.0 / k_mean if k_mean > 0 else None,
        "xvalues": xvalues, "spectrum": spectrum}
    print(f"Phosphorescence of {label}: {NM_PER_CM / min(energies):.0f} nm, mean k_r = {k_mean:.3g} s-1")


def _emitting_state_label(computed_data, log_idx, emi_index):
    """S1, T1... of the optimized state, as in the report (naming.state_label); the console wrote
    "S<global rank>" until 28/11/2026, "S1" for the T1 optimization of H2CO (review finding 1.13)."""
    from quchemreport.utility_services.naming import state_label
    sym = computed_data.results.excited_states.et_sym[log_idx]
    if sym and 0 <= emi_index < len(sym):
        return state_label(sym, emi_index)
    return f"state {emi_index + 1}"


def compute_optimized_es_transitions_and_EDD(computed_data: ComputedData, ref_data: LogData, emi_state, log_idx, report_type, step, nproc, restart=False, verbose=False):
    """Density difference, charge-transfer indices and dipole of the emitting state of one
    optimized excited state model (skipped for text reports).

    Parameters
    ----------
    computed_data : ComputedData
    ref_data : LogData or None
        Model whose orbitals are used: the optimized excited state itself when it has them,
        otherwise the ground-state reference (approximate, with a warning).
    emi_state : int
        Emitting state (1-based).
    log_idx : int
    report_type : str
    step : float
    nproc : int
    restart, verbose : bool, optional
    """
    if report_type == 'text':
        return
    
    et_transitions = computed_data.results.excited_states.et_transitions[log_idx]
    
    # Skip if data is missing
    if (
        et_transitions is None
        or emi_state is None
    ):
        return
    
    emi_index = emi_state - 1
    if (
        emi_index < 0
        or emi_index >= len(et_transitions)
    ):
        print("Incoherent excited state optimization detected. Problem with root number")
        print(f"Emission state (user input) = {emi_state} ; expected to be within [1, {len(et_transitions)}]")
        return

    emi_transition = et_transitions[emi_index]
    
    if ref_data is None:
        print("Warning: emission EDD skipped: no log file with MO coefficients for the reference.")
        return
    
    # Calculating Electronic density difference discretization and transition property (Tozer lambda and charge tranfer)
    print("Calculating the emission electronic density difference of optimized excited states.")
    
    computed_data.derived.optimized_excited_states.Tozer_lambda[log_idx] = [None] * len(et_transitions)
    computed_data.derived.optimized_excited_states.d_ct[log_idx] = [None] * len(et_transitions)
    computed_data.derived.optimized_excited_states.q_ct[log_idx] = [None] * len(et_transitions)
    computed_data.derived.optimized_excited_states.all_data_dip[log_idx] = [None] * len(et_transitions)
    
    ## Discretization of all MO used in the transition
    TD_output = None
    grid_X = None
    grid_Y = None
    grid_Z = None
    
    try:
        # Compute the TD_ouput with only the data for the emi_transition (only for the user-given state)
        deexc = computed_data.results.excited_states.et_deexcitations[log_idx]
        TD_output, grid_X, grid_Y, grid_Z = calc_orb.TD(
            ref_data, [emi_transition], grid_step=step, nproc=nproc,
            deexcitations=[deexc[emi_index]] if deexc and emi_index < len(deexc) else None)
    except MemoryError :
        sys.stderr.write('\n\nERROR: Memory Exception during discretization of MO used in the transitions\n')
    
    computed_data.derived.optimized_excited_states.TD_output[log_idx] = TD_output
    computed_data.derived.optimized_excited_states.grid_X[log_idx] = grid_X
    computed_data.derived.optimized_excited_states.grid_Y[log_idx] = grid_Y
    computed_data.derived.optimized_excited_states.grid_Z[log_idx] = grid_Z
    
    print(f"\nComputing Optimized Excited State transition for {_emitting_state_label(computed_data, log_idx, emi_index)} done.")
    
    if TD_output is not None and TD_output[0] is None:
        print("Warning: no excitation amplitudes for the emitting state: no emission EDD.")
        TD_output = None

    if TD_output is not None:
        # Using TD_output[0] instead of the index of the transition as TD_output only contain the transition of index emi_index here
        ct_dip = TD_output[0][2][3:]
        data_dip = {"CTDIP" : ct_dip}
        computed_data.derived.optimized_excited_states.all_data_dip[log_idx][emi_index] = data_dip
        # Transition density and dipole of the emission (same transition, from the excited state)
        eldips = computed_data.results.excited_states.et_eldips[log_idx]
        magdips = computed_data.results.excited_states.et_magdips[log_idx]
        et_sym = computed_data.results.excited_states.et_sym[log_idx]
        magdip = (magdips[emi_index] if magdips is not None and emi_index < len(magdips)
                  and is_chiral(computed_data.results.excited_states.et_rot[log_idx]) else None)
        tdm = transition_dipole(TD_output[0], eldips[emi_index] if eldips is not None and emi_index < len(eldips) else None,
                                et_sym[emi_index] if et_sym else None, emi_transition, magdip)
        add_dissymmetry(tdm, computed_data.results.excited_states.et_rot[log_idx], emi_index)
        computed_data.derived.optimized_excited_states.transition_dipoles[log_idx] = [None] * len(et_transitions)
        computed_data.derived.optimized_excited_states.transition_dipoles[log_idx][emi_index] = tdm

    if TD_output is None:
        return

    # Extract the calculated values of the tozer_lambda, d_CT, Q_CT
    # Using TD_output[0] instead of the index of the transition as TD_output only contain the transition of index emi_index here
    computed_data.derived.optimized_excited_states.Tozer_lambda[log_idx][emi_index] = TD_output[0][1]
    computed_data.derived.optimized_excited_states.d_ct[log_idx][emi_index] = TD_output[0][2][0]
    computed_data.derived.optimized_excited_states.q_ct[log_idx][emi_index] = TD_output[0][2][1]
    
    # TODO : TO CHECK : NOT USED FOR NOW
    # # Extract calculated values of Mu_CT and e- barycenter and hole barycenter
    # computed_data.derived.optimized_excited_states.mu_ct[emi_index] = TD_output[emi_index][2][2]
    # computed_data.derived.optimized_excited_states.e-_barycenter[emi_index] = TD_output[emi_index][2][3].tolist()
    # computed_data.derived.optimized_excited_states.hole_barycenter[emi_index] = TD_output[emi_index][2][4].tolist()
    
    print(f"Computing Optimized Excited State EDD for {_emitting_state_label(computed_data, log_idx, emi_index)} done")


def optimized_state_energy(total_energy: Optional[float], total_energy_method: Optional[str],
                           et_energies: Optional[List[float]], state: int) -> tuple[Optional[float], Optional[str]]:
    """Energy E_Sn(R_Sn) of the optimized excited state ``state`` (1-based, excited_state_number)
    of an opt_es / freq_es model: its SCF energy plus the excitation energy of that state.

    Returns
    -------
    (float or None, str or None)
        The energy in hartree, or None and the reason it is not computed.
    """
    if total_energy is None:
        return None, "no total energy"
    # The excitation energies of a TD-DFT/CIS log are relative to its SCF ground state. Not
    # measured for an MP2, double-hybrid or coupled-cluster ground state (no such excited-state
    # log in tests/data): left empty rather than guessed.
    if total_energy_method != "SCF":
        return None, f"the ground-state energy is a {total_energy_method} energy, not an SCF energy"
    if not et_energies or state > len(et_energies):
        return None, f"the log has no excited state {state}"
    # et_energies: cclib's cm-1, converted back with cclib's own factor (as printed in the log)
    return total_energy + hartree_from_cm1_cclib(et_energies[state - 1]), None


def compute_optimized_state_energies(computed_data: ComputedData, list_data_models: List[LogData],
                                     config: Config) -> None:
    """Energy of the optimized excited state of every opt_es / freq_es model
    (results.wavefunction.optimized_state_energy).

    Why (review finding 1.2, maintainer's decision of 03/12/2026): the total energy of an
    opt_es / freq_es log (cclib's last SCF energy) is the ground state at the excited-state
    geometry, E_S0(R_Sn), not the optimized state: the acetone OPT_ES1 of the review gave
    -192.89516 instead of E(TD) -192.78044 hartree. E_S0(R_Sn) is kept (vertical emission =
    E_Sn(R_Sn) - E_S0(R_Sn)) and E_Sn(R_Sn) is added here.

    E_Sn(R_Sn) = E_SCF + excitation energy of state n of the log (the last TD block, at the final
    geometry). Measured on the 12 opt_es / freq_es logs of tests/data on 03/12/2026 (Gaussian 09
    and ORCA 6.1; h2co S1 and T1, O2, acetone S1 and T1 with SOC; TDA): within 1.5e-6 hartree of
    the program's own value, Gaussian "Total Energy, E(TD-HF/TD-KS)" (excitation energies printed
    in eV with 4 decimals) and ORCA FINAL SINGLE POINT ENERGY. One formula for both programs.

    Limit: n indexes the states of the log, as everywhere excited_state_number is used. All the
    test logs give the optimized state; an ORCA job with singlets and triplets that optimizes an
    upper state is not checked (state crossings: Jablonski point of the review, later).
    """
    wavefunction = computed_data.results.wavefunction
    for i, log in enumerate(list_data_models):
        jobs = log.comp_details.general.job_type or []
        if not any("_es" in jb for jb in jobs):
            continue
        state = config.logfiles[log.metadata.config_idx].excited_state_number
        energy, reason = optimized_state_energy(wavefunction.total_molecular_energy[i],
                                                wavefunction.total_energy_method[i],
                                                computed_data.results.excited_states.et_energies[i], state)
        wavefunction.optimized_state_energy[i] = energy
        if energy is None:
            print(f"Warning: {log.metadata.log_file}: energy of the optimized excited state {state} not "
                  f"computed ({reason}).")


def compute_optimized_excited_states(computed_data: ComputedData, list_data_models: List[LogData],
                                     ref_data: LogData, config: Config, report_type: str,
                                     compute_flags: ComputeFlags, step: float, settings: Settings) -> None:
    
    """Spectra, transitions and density differences of every optimized excited state model
    (types opt_es, freq_es).

    Parameters
    ----------
    computed_data : ComputedData
    list_data_models : list of LogData
    ref_data : LogData or None
    config : Config
    report_type : str
    compute_flags : ComputeFlags
    step : float
    settings : Settings
        Settings of the report: nproc, spectrum range.
    """
    do_emi = compute_flags.compute_optimized_es_emi_spectrum
    do_CPL = compute_flags.compute_optimized_es_CPL_spectrum
    do_transitions_and_EDD = compute_flags.compute_optimized_es_transitions_and_EDD
    
    # Skip if no output enabled
    if (
        do_emi == False
        and do_CPL == False
        and do_transitions_and_EDD == False
    ):
        return
    
    print("\n=================================================================")
    print(" Compute : Computing Optimized Excited States")
    print("=================================================================")
    
    for log_idx,log in enumerate(list_data_models):
        log_file = log.metadata.log_file
        jobs = log.comp_details.general.job_type
        
        if not any("_es" in jb for jb in jobs):
            continue
        
        emi_state = config.logfiles[log.metadata.config_idx].excited_state_number
        
        if (do_emi or do_CPL):
            print("\n-----------------------------------------------------------------")
            print(" Compute : Computing Optimized Excited States : Absorption and CPL Spectrum")
            print(f" (Source : {log_file})")
            print("-----------------------------------------------------------------")
            
            compute_optimized_es_emi_and_CPL_spectrum(computed_data, log_idx, emi_state, do_emi, do_CPL,
                                                      settings.spectra.range_cm)
            if do_emi:
                compute_phosphorescence(computed_data, log_idx, emi_state, settings.spectra.range_cm)
        
        
        if do_transitions_and_EDD:
            print("\n-----------------------------------------------------------------")
            print(" Compute : Computing Optimized Excited States : Transition and EDD")
            print(f" (Source : {log_file})")
            print("-----------------------------------------------------------------")

            # The excitation amplitudes of this log refer to its own orbitals, at the optimized
            # excited state geometry: use them when the log has them (pop=full gfprint).
            orbitals = log if _has_orbitals(log) else ref_data
            if orbitals is log:
                print(f"Emission EDD from the orbitals and geometry of {log_file}.")
            elif ref_data is not None:
                print(f"Warning: {log_file} has no MO coefficients or basis set (add pop=full gfprint to the "
                      "excited state optimization): the emission EDD, Lambda, d_CT and q_CT use the orbitals "
                      f"and geometry of the ground-state reference {ref_data.metadata.log_file} (approximate).")
            computed_data.derived.optimized_excited_states.orbitals_log_idx[log_idx] = next(
                (i for i, model in enumerate(list_data_models) if model is orbitals), None)

            compute_optimized_es_transitions_and_EDD(computed_data, orbitals, emi_state, log_idx, report_type, step,
                                                     settings.nproc)


def _has_orbitals(model: LogData):
    """Whether a model has what the grids need: MO coefficients, basis set and AO names."""
    general = model.comp_details.general
    mo_coefs = model.results.wavefunction.MO_coefs
    return (mo_coefs is not None and len(mo_coefs) in (1, 2)
            and general.basis_set is not None and general.ao_names is not None)


def compute_data(list_data_models: List[LogData], validated_data: ValidatedData, config: Config,
                 compute_flags: ComputeFlags, settings: Settings, step: float = GRID_STEP) -> ComputedData:
    """Run all the computations of the report.

    Parameters
    ----------
    list_data_models : list of LogData
        Parsed models.
    validated_data : ValidatedData
        Conformity results (reference, model used for the grids).
    config : Config
    compute_flags : ComputeFlags
        Computations to run.
    settings : Settings
        Settings of the report (execution_engine.engine.build_settings): nproc, spectrum range.
    step : float, optional
        Grid step (bohr), GRID_STEP by default.

    Returns
    -------
    ComputedData
    """
    nproc = settings.nproc
    print(f"Grid computations with nproc = {nproc}" + (" (resources.nproc)" if config.resources.nproc else " (default)"))
    
    # Init the ComputedData object
    len_logfiles = len(list_data_models)
    computed_data: ComputedData = init_computed_data(len_logfiles)
    
    # Manage output dir
    # folder chosen at launch (execution_engine.output_folder)
    output_dir = config.output.report_folder()
    os.makedirs(output_dir, exist_ok=True)
    computed_data.metadata.output_dir = output_dir
    computed_data.metadata.spectrum_fwhm = config.output.spectrum_fwhm
    
    # Get report type
    report_type = config.output.verbosity
    
    # Copy idx for reference logfile
    computed_data.metadata.ref_log_file_idx = validated_data.ref_log_file_idx
    ref_data = validated_data.data_for_discretization
    
    # Extract and aggregate data from each log file (simple data from the reference log)
    extract_simple_data(list_data_models, list_data_models[validated_data.ref_log_file_idx], computed_data)

    # Energy of the optimized excited states (opt_es, freq_es): no flag, a sum per model
    compute_optimized_state_energies(computed_data, list_data_models, config)

    # Compute molecule representations
    if compute_flags.compute_molecule_representations:
        compute_molecule_representations(computed_data)
    
    # Compute MO_labels and MO_indexes for the user-defined MO_list
    if compute_flags.compute_all_MO_labels_and_indexes:
        compute_all_MO_labels_and_indexes(computed_data, list_data_models, config)
    
    # Compute MO Diagram Data
    if compute_flags.compute_MO_diagrams:
        compute_MO_diagrams(computed_data, ref_data, nproc, step)
    
    precomputed_rho_opt = None
    
    # Compute MEP Maps
    if compute_flags.compute_MEP_maps:
        precomputed_rho_opt = compute_MEP_maps(computed_data, ref_data, nproc, step)

    # Compute indices for the Population Analysis
    if compute_flags.compute_population_analysis_indices:
        compute_population_analysis_indices(computed_data)
    
    # Compute Reactivity Section
    compute_reactivity(computed_data, validated_data, ref_data, list_data_models, compute_flags, step, precomputed_rho_opt=precomputed_rho_opt,
                       nproc=nproc)
    
    # Rotatory strengths in the velocity gauge (every log with velocity and magnetic dipoles)
    compute_velocity_rotatory_strengths(computed_data)

    # Compute Excited States
    compute_excited_states(computed_data, list_data_models, ref_data, config, compute_flags, step, settings)

    # Compute Optimized Excited State
    compute_optimized_excited_states(computed_data, list_data_models, ref_data, config, report_type, compute_flags, step,
                                     settings)
        
    
    return computed_data
