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
inconsistent electron counts are detected before any grid is computed
(electron_count.electron_count_error).
"""

import numpy as np
from quchemreport.utility_services.parameters import GRID_STEP

from quchemreport.utility_services.log_data import LogData

from quchemreport.data_enrichment import qmckl_backend


## Calculations
def MOs_on_grid(data_model: LogData, MO_list, spin="none", grid_step=GRID_STEP, nproc=4):
    """Molecular orbitals of a model on the grid.

    Parameters
    ----------
    data_model : LogData
        Model with the basis set and the MO coefficients.
    MO_list : list of int
        0-based indexes of the orbitals (naming.orbital_index; labels such as "lumo+2" were
        also accepted until 04/12/2026).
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
    return wf.mo([int(i) for i in MO_list], spin_index, X, Y, Z), X, Y, Z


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


def nto_picture_grid(reference: LogData, pair, images, nproc):
    """Hole and electron of one NTO pair (utility_services.computed_data.NTOPair) on the grid of
    their pictures: every k-th point of the common grid, k = images.reduction_smooth
    (output.image_grid_reduction), only those points being evaluated. Returns nto_pair's
    (values, X, Y, Z).

    Called twice for each pair, with the same arguments: by data_enrichment
    (isovalues.nto_isovalues: the iso-values of the captions) and by the pictures stage
    (generate_visualization.output_nto_images: the surfaces). The grids are not kept in between.
    Why (audit point E1, decision of Thomas Cauchy, 09-10/12/2026): recomputing a pair costs about
    4-5 s (camphor_g09 4.2 s, [6]helicene 4.9 s per pair with 4 threads; 2 % of the report), holding
    the grids of every pair 38.6 MiB (camphor) to 69.6 MiB ([6]helicene) per pair, 1.36 GiB for the
    20 pairs of [6]helicene. Rejected: storing the grids (memory); storing them for medium molecules
    only (two code paths for 2 % of the time); a sha256 check of the recomputed grid (costs about as
    much as the iso-value itself). The two calls give the same arrays bit for bit (measured on 24
    pairs; tests/test_isovalues.py checks it on a real log, and the snapshot case h2co_nto checks the
    pictures): this function is the only place where their arguments are chosen.
    """
    return nto_pair(reference, pair.hole, pair.electron, grid_step=GRID_STEP, nproc=nproc,
                    reduction=images.reduction_smooth)
