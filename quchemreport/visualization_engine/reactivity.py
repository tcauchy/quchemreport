"""3D pictures of the Fukui functions and of the dual descriptor.

Moved from scene_3d.py, unchanged (step 8 of the review, 04/12/2026).
"""

from collections.abc import Sequence
from mayavi import mlab
import numpy as np
from numpy.typing import ArrayLike
import os
from quchemreport.data_enrichment.isovalues import PICTURE_GRID, cutoffs
from quchemreport.utility_services.computed_data import Isovalue
from quchemreport.utility_services.settings import ImageSettings
from quchemreport.visualization_engine.scene_3d import (
    AtomPairs,
    _init_scene,
    _iso_surfaces,
    _reduced_grid,
    _save_views)


@_reduced_grid(PICTURE_GRID["fukui"])
def viz_fukui_function(data: np.ndarray, X: np.ndarray, Y: np.ndarray, Z: np.ndarray, elements_3D_coords: ArrayLike,
              atom_pairs: AtomPairs, atoms_Z: Sequence[int], file_name: str | None = None,
              size: tuple[int, int] | None = None, *, isovalue: Isovalue,
              images: ImageSettings) -> dict[str, Isovalue]:
    """Picture of a Fukui function (naming.fukui_picture) at the common iso-value +/-c given (rule of
    images.isovalues["fukui"], data_enrichment.isovalues; until 08/12/2026 30 % of the sum of each
    sign).

    Parameters
    ----------
    data : numpy.ndarray
        Fukui function on the grid (data_enrichment.conceptual_dft.fukui_function).
    X, Y, Z : numpy.ndarray
    elements_3D_coords, atom_pairs, atoms_Z :
        See _init_scene.
    file_name : str, optional
        Path of the picture (naming.fukui_picture: f_plus or f_minus).
    size : tuple of int, optional
    isovalue : Isovalue
        Its iso-value (FukuiData.isovalue; computed here until 09/12/2026, audit point E1).
    images : ImageSettings
        Settings of the pictures (as viz_MO).

    Returns
    -------
    dict
        File name (without folder) of the picture -> its iso-value (for the captions).
    """

    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    iso = isovalue
    Cutoffp, Cutoffn = cutoffs(data, iso)
    F_data = mlab.pipeline.scalar_field(X, Y, Z, data, figure=figure)
    _iso_surfaces(F_data, figure, [(Cutoffp, images.colors.rgb["fukui"]["positive"]),
                                    (Cutoffn, images.colors.rgb["fukui"]["negative"])], images.specular)
    
    if file_name is not None:
        _save_views(figure, file_name, elements_3D_coords, atom_pairs, atoms_Z, size,
                    images=images)
    # Closed as in the other viz_* functions. Until 30/11/2026 only the surfaces were removed:
    # the figure, with its skeleton, stayed open in the Mayavi engine until the end of the
    # process (3 figures per report with Fukui functions; review journal, section 6).
    mlab.close(figure)
    return {} if file_name is None else {os.path.basename(file_name): iso}


@_reduced_grid(PICTURE_GRID["fukui"])
def viz_dual_descriptor(data: np.ndarray, X: np.ndarray, Y: np.ndarray, Z: np.ndarray, elements_3D_coords: ArrayLike,
              atom_pairs: AtomPairs, atoms_Z: Sequence[int], file_name: str | None = None,
              size: tuple[int, int] | None = None, *, isovalue: Isovalue,
              images: ImageSettings) -> dict[str, Isovalue]:
    """Picture of the dual descriptor (naming.dual_descriptor_picture) at the iso-value given, by the
    rule of the Fukui functions (images.isovalues["fukui"]); parameters as viz_fukui_function.
    """
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    iso = isovalue
    Cutoffp, Cutoffn = cutoffs(data, iso)

    F_data = mlab.pipeline.scalar_field(X, Y, Z, data, figure=figure)
    _iso_surfaces(F_data, figure, [(Cutoffp, images.colors.rgb["fukui"]["positive"]),
                                    (Cutoffn, images.colors.rgb["fukui"]["negative"])], images.specular)

    if file_name is not None:
        _save_views(figure, file_name, elements_3D_coords, atom_pairs, atoms_Z, size,
                    images=images)
        # np.save("{}-Fdual.npy".format(file_name), data)
    mlab.close(figure)   # as viz_fukui_function
    return {} if file_name is None else {os.path.basename(file_name): iso}
