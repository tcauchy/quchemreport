"""Computations of the report: molecular orbitals (labels, diagrams, degenerate pairs), molecular
electrostatic potential maps and population analysis.

Moved from compute.py, unchanged (step 7 of the review, 04/12/2026).
"""

from typing import List
import numpy as np
from quchemreport.config.config import Config
from quchemreport.data_enrichment import orbitals_on_grid, electron_count, electrostatic_potential, mep_surface
from quchemreport.utility_services.computed_data import ComputedData, MODiagramsComputedData
from quchemreport.utility_services.log_data import LogData
from quchemreport.utility_services.units import (ANGSTROM_PER_BOHR)
from quchemreport.utility_services.naming import orbital_index, orbital_label, parse_orbital_label
from quchemreport.utility_services import messages
from quchemreport.data_enrichment.section_status import mark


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
        parsed = parse_orbital_label(label)
        if parsed:
            label_data.append(parsed)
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
        # same index as below (naming.orbital_index)
        if not 0 <= orbital_index(acronym, offset, HO_ind[0]) <= max_MO_index:
            w = True
        if len(HO_ind) == 2 and not 0 <= orbital_index(acronym, offset, HO_ind[1]) <= max_MO_index:
            w = True
            
        if w == True:
            warning = True
        else:
            valid_labels.append((acronym,offset))
    
    if warning:
        messages.warning(f"some labels are invalid for {log_file}. Labels kept: {valid_labels}")
        
    MO_labels = []
    MO_indexes = []
    
    if len(HO_ind) == 2:
        for i in range(2):
            spin = ['alpha', 'beta'][i]
            
            spin_labels = []
            spin_indexes = []
            for (acronym, offset) in valid_labels:
                spin_labels.append(f"{orbital_label(acronym, offset)}_{spin}")
                spin_indexes.append(orbital_index(acronym, offset, HO_ind[i]))
            
            MO_labels.append(spin_labels)
            MO_indexes.append(spin_indexes)
    else:
        spin_labels = []
        spin_indexes = []
        
        for (acronym, offset) in valid_labels:
            spin_labels.append(orbital_label(acronym, offset))
            spin_indexes.append(orbital_index(acronym, offset, HO_ind[0]))
            
        MO_labels.append(spin_labels)
        MO_indexes.append(spin_indexes)
        
    return MO_labels, MO_indexes


        


def compute_all_MO_labels_and_indexes(computed_data: ComputedData, list_data_models: List[LogData], config: Config):
    """Labels and indexes of the requested orbitals for every model."""
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing MO Labels and Indexes")
    messages.info("=================================================================")
    
    for i,log in enumerate(list_data_models):
        log_file = log.metadata.log_file
        
        # Compute MO_lables and MO_index if the required data is available
        # Otherwise MO_lables and MO_indexes both set to None
        MO_labels, MO_indexes = compute_MO_labels_and_indexes(log, config, log_file)
        
        computed_data.derived.wavefunction.MO_analysis.MO_labels[i] = MO_labels
        computed_data.derived.wavefunction.MO_analysis.MO_indexes[i] = MO_indexes
        computed_data.derived.wavefunction.MO_analysis.degenerate_groups[i] = degenerate_groups(
            computed_data.results.wavefunction.MO_energies[i], MO_indexes)
        
        if (
            MO_labels is not None
            and MO_indexes is not None
        ):
            messages.debug(f"MO Labels and MO Indexes done for {log_file}")


# Orbitals closer than this in energy (eV) are degenerate (the programs print 5 decimals in
# hartree, 3e-4 eV)
DEGENERATE_EV = 0.01


def degenerate_partners(energies, index, tol=DEGENERATE_EV):
    """Indexes of the other orbitals degenerate with orbital index (energies of one spin, eV)."""
    if energies is None or index is None or not 0 <= index < len(energies):
        return []
    return [k for k in range(len(energies)) if k != index and abs(energies[k] - energies[index]) < tol]


def degenerate_groups(energies, indexes):
    """Per spin, the groups (sorted indexes, each group once, in the order of the requested
    orbitals) of the requested orbitals that have degenerate partners (degenerate_partners);
    None without energies or requested orbitals.

    energies: MO energies of the model per spin (eV); indexes: requested orbitals per spin
    (MO_analysis.MO_indexes). The report names these groups (report_generator.wavefunction.
    degenerate_note); computed there until 10/12/2026 (audit point E1: every number in
    data_enrichment)."""
    if not energies or not indexes:
        return None
    groups = []
    for spin, idx_list in enumerate(indexes):
        spin_groups = []
        for i in idx_list:
            partners = degenerate_partners(energies[spin], i)
            if partners and sorted([i] + partners) not in spin_groups:
                spin_groups.append(sorted([i] + partners))
        groups.append(spin_groups)
    return groups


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
        messages.warning("MO diagrams skipped: no log file with MO coefficients for the reference.")
        mark(computed_data, "molecular_orbitals", "unavailable", "no log file with MO coefficients for the reference")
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
        mark(computed_data, "molecular_orbitals", "unavailable",
             "no HOMO index or no orbital to draw for the reference")
        return
    
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing MO Diagrams")
    messages.info("=================================================================")

    if len(HO_ind) == 2:
        messages.info("Unrestricted calculation detected")
        
        for i in range(2):
            spin = ['alpha', 'beta'][i]
            
            MO_list = MO_indexes[i]
            discretized_MO_voxels, grid_X, grid_Y, grid_Z = orbitals_on_grid.MOs_on_grid(ref_data, MO_list, spin, grid_step=step, nproc=nproc)
            direction, centre, _ = _view_and_centre(ref_data)
            show_degenerate_pairs(discretized_MO_voxels, list(MO_list), ref_data.results.wavefunction.MO_energies[i],
                                  grid_X, grid_Y, grid_Z, direction, centre,
                                  lambda k, spin=spin: orbitals_on_grid.MOs_on_grid(ref_data, [k], spin, grid_step=step, nproc=nproc)[0][0])
            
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
            # the indexes, as for the unrestricted orbitals above: until 04/12/2026 the labels were
            # given and parsed again by orbitals_on_grid (step 10 of the review)
            discretized_MO_voxels, grid_X, grid_Y, grid_Z = orbitals_on_grid.MOs_on_grid(ref_data, MO_indexes[0], spin="none", grid_step=step, nproc=nproc)
            direction, centre, _ = _view_and_centre(ref_data)
            show_degenerate_pairs(discretized_MO_voxels, list(MO_indexes[0]), ref_data.results.wavefunction.MO_energies[0],
                                  grid_X, grid_Y, grid_Z, direction, centre,
                                  lambda k: orbitals_on_grid.MOs_on_grid(ref_data, [k], spin="none", grid_step=step, nproc=nproc)[0][0])
            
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
        rho, MEP, grid_X, grid_Y, grid_Z, precomputed_rho_opt = electrostatic_potential.MEP_on_grid(ref_data, grid_step=step, nproc=nproc)
        return rho, MEP, grid_X, grid_Y, grid_Z, precomputed_rho_opt
    except MemoryError:
        return None


def compute_MEP_maps(computed_data, ref_data, nproc, step):
    
    """Molecular electrostatic potential of the reference and its extrema on the surface.

    The MEP grid (data_enrichment.electrostatic_potential.MEP_on_grid) is stored with the density; its
    local minima and maxima on the 0.001 e-/bohr3 density isosurface (mep_surface) and the
    half-width of the colour scale of the picture, which depends on the charge, are stored too. A
    MEP that cannot be computed (missing data, electron count inconsistent with an ECP, memory) is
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
    messages.info("\n=================================================================")
    messages.info(" Compute : Computing MEP Maps")
    messages.info("=================================================================")
    
    if ref_data is None:
        messages.warning("MEP map skipped: no log file with MO coefficients for the reference.")
        mark(computed_data, "mep", "unavailable", "no log file with MO coefficients for the reference")
        return None
    problem = electron_count.electron_count_error(ref_data)
    if problem:
        messages.warning(f"MEP map skipped: {problem}.")
        mark(computed_data, "mep", "unavailable", problem, ref_data.metadata.log_file)
        return None
    
    
    # The MEP runs in the current process. From 06/09/2025 to 29/11/2026 the code also had a
    # second path, switched off (USE_MULTIPROCESSING = False) and never used: the MEP ran in a
    # child process (multiprocessing), so that a computation killed by the operating system for
    # lack of memory (signal 9, which no try/except can catch) would only skip the MEP instead
    # of stopping the whole report. It was removed (review point 2.2) because it was never run
    # or tested and it read the result queue twice, so it would have lost the result. If
    # memory kills come back, rewrite that idea and test it on a case that really runs out.
    # Any other exception is a bug: it skips the MEP only, with its traceback (Thomas Cauchy's
    # decision of 06/12/2026, review step 11.2: a bug of the MEP must not cost the rest of the
    # report; until then it printed one line "Error during MEP computation: ..." without the
    # traceback, so the bug could not be found).
    try:
        result = compute_MEP_worker_direct(ref_data, nproc, step)
        if result is None:
            messages.warning(f"not enough memory for the MEP map (grid step {step} bohr): no MEP in the "
                             "report. Run the report on a node with more memory.")
            mark(computed_data, "mep", "unavailable", f"not enough memory (grid step {step} bohr)")
            return None
        rho, MEP, grid_X, grid_Y, grid_Z, precomputed_rho_opt = result
    except Exception:
        messages.bug_warning("the MEP map")
        mark(computed_data, "mep", "failed", "error in the MEP map (traceback in quchemreport.log)")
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
        computed_data.derived.wavefunction.MEP_maps.surface_extrema = mep_surface.as_extrema(mep_surface.merge_rings(
            extrema, coords, _view_and_centre(ref_data)[2],
            tie=mep_surface.NEAREST_ATOM_TIE * float(grid_X[1, 0, 0] - grid_X[0, 0, 0])))
        # in quchemreport.log (audit point E4, 07/12/2026)
        messages.debug(f"MEP extrema on the {mep_surface.MEP_SURFACE_ISOVALUE} e-/bohr3 surface: {len(extrema)} "
                       f"found, {len(computed_data.derived.wavefunction.MEP_maps.surface_extrema)} after "
                       "merging those of a ring")
    # No failure is expected here (an empty surface gives no extrema): an exception is a bug,
    # which skips the extrema only, with its traceback (review step 11, Thomas Cauchy's decision
    # of 06/12/2026, as for the MEP; until then one line without the traceback).
    except Exception:
        messages.bug_warning("the MEP surface extrema")
        mark(computed_data, "mep", "failed", "error in the MEP surface extrema (traceback in quchemreport.log)")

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
