"""3D picture of the topology of the molecule (Mayavi scene of visu_mayavi).

Moved from visu_mayavi.py, unchanged (step 8 of the review, 04/12/2026).
"""

from collections.abc import Sequence
from mayavi import mlab
import numpy as np
from numpy.typing import ArrayLike
from quchemreport.utility_services import units
from quchemreport.utility_services.settings import ImageSettings
from quchemreport.visualization_engine.visu_mayavi import (
    AtomPairs,
    BOND_RADIUS,
    _init_scene,
    _point_labels,
    _savefig,
    _size,
    fit_camera,
    tab,
    views_of,
    write_labels)
from quchemreport.utility_services.naming import second_view


## Visualize

# Margin of the molecule picture (FRAME_MARGIN elsewhere): room for the atom labels
TOPOLOGY_MARGIN = 1.3


# Radius of the atom spheres of _init_scene (bohr; scale_factor 0.5 is the diameter)
ATOM_RADIUS = 0.25


def viz_topology(elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int],
                 file_name: str | None = None, size: tuple[int, int] | None = None, *, images: ImageSettings) -> None:
    """Picture of the molecule with the symbol and number of each atom (naming.topology_picture),
    from the first view of the other pictures, so that the numbers can be followed.

    Parameters
    ----------
    elements_3D_coords, atom_pairs, atoms_Z :
        Geometry (Angstrom), bonds and atomic numbers (see _init_scene).
    file_name : str, optional
        Path of the picture (naming.topology_picture); the second view adds "_cam2"
        (naming.second_view).
    size : tuple of int, optional
    images : ImageSettings
        Settings of the pictures (size when size is not given, views, renderer...).
    """
    size = _size(size, images)
    geom = np.array(elements_3D_coords).reshape((-1,3))/units.ANGSTROM_PER_BOHR
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    texts = [tab[z][1] + str(i + 1) for i, z in enumerate(atoms_Z)]
    # Second picture when the other pictures have one (camera.choose_views, output.camera_views),
    # so that the atom numbers can be followed on both
    for k, view in enumerate(views_of(elements_3D_coords, atom_pairs, atoms_Z, images)[:2]):
        # wider margin: the labels are written outside the atoms
        fit_camera(figure, view, margin=TOPOLOGY_MARGIN)
        if file_name is None:
            continue
        name = file_name if k == 0 else second_view(file_name)
        _savefig(figure, name, size, images=images)
        labels, avoid = _point_labels(figure, size, geom, texts, ATOM_RADIUS,
                                      bonds=atom_pairs, bond_radius=BOND_RADIUS)
        write_labels(name, labels, avoid)
    mlab.close()
