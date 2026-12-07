
## -*- encoding: utf-8 -*-

"""3D pictures of the molecule and of the grids (Mayavi/VTK, off-screen rendering).

Every picture starts from the same scene (_init_scene: atoms as spheres, bonds as tubes, in bohr),
adds iso-surfaces or a coloured surface, and is saved from the camera views chosen from the
geometry (utility_services.camera, _save_views): one picture, plus ``_cam2`` for the
molecules that need a second view. The iso-values are chosen so that the surfaces enclose a
fixed share of the integrated values (CalcCutOff). Grids are drawn on every k-th point
(output.image_grid_reduction, _reduced_grid); the numerical results keep the full grid.

The choices of the MEP pictures (opaque surface with the skeleton drawn over it, fixed colour
scale, turbo colour table) and of the camera are explained where they are made
(viz_Potential, _save_views_through, fit_camera).
"""

import locale
from collections.abc import Sequence

from mayavi import mlab
from mayavi.core.module import Module
from mayavi.core.scene import Scene
from mayavi.core.source import Source
import numpy as np
from numpy.typing import ArrayLike
import functools
import inspect
import os

# Importing mlab starts Qt, which sets the numeric locale of the whole process to the user's one
# (LANG). From then on, the C and C++ libraries that read or write numbers as text use it: in
# a French session (the lab machines) they write "0,757200" and read "0.7572" as 0. Measured
# on 30/11/2026 with the conda environment of /applis under xvfb-run, LANG=fr_FR.UTF-8:
# LC_NUMERIC goes from C to fr_FR.UTF-8 at "from mayavi import mlab" (not at the first figure),
# C strtod("0.7572") = 0.0 and RDKit's XYZ reader puts the second atom of H2 at z = 0. Python
# itself (float, f-strings), numpy and cclib do not depend on it. Loading Tcl also sets it to
# C (cclib imports openbabel.pybel, which imports tkinter), but in a run cclib is loaded first
# (parser_engine), then generate_visualization imports this module: from there on, the run was
# in the French locale (measured on the import of execution_engine.engine, as cli.py does).
# The numeric locale is put back to C here, once, for the whole process; it was then
# still C after a figure and a savefig (same measurement). Qt needs nothing from it (off-screen,
# no widget). The two places that had been protected one by one stay so: molecules are built
# atom by atom for RDKit (molecule_graph.py) and the POV-Ray export switches to C around the
# export (povray.export), in case a library sets the locale again later in the process.
locale.setlocale(locale.LC_NUMERIC, "C")


from quchemreport.utility_services import units

## Import mayavi defaults parameters
from quchemreport.visualization_engine import povray
from quchemreport.utility_services.parameters import surf_opacity
from quchemreport.utility_services.settings import ImageSettings
from quchemreport.utility_services import camera
from quchemreport.utility_services.geometry import kabsch_rotation
from quchemreport.utility_services.naming import second_view
from quchemreport.utility_services import messages

# Bonds of a geometry: index pairs, both directions (LogData connectivity)
AtomPairs = Sequence[tuple[int, int]]
# The settings of the pictures (size, grid reductions, camera views, specular intensity,
# renderer, colours, reference geometry) are given to each viz_* function as
# images=settings.ImageSettings (built by execution_engine.engine.build_settings; the reference
# geometry is added by generate_visualization). Until 02/12/2026 (review step 5) they were global
# variables of this module (width, height, SPECULAR, image_grid_reduction, CAMERA_VIEWS,
# REFERENCE_GEOMETRY), of povray (_executable, _threads) and of parameters (surface_colors), set
# by set_image_size, set_specular, set_image_grid_reduction, set_camera_views,
# set_reference_geometry, set_renderer and parameters.set_surface_colors. Until 02/12/2026 the
# argument images could be left out (DEFAULT_IMAGES = ImageSettings()): a forgotten argument then
# drew silently with the default settings; it is now required (maintainer's decision, 02/12/2026).

# Specular reflections of the atoms, bonds and iso-surfaces (output.specular, ImageSettings.specular):
# intensity 0-1 of white highlights, Phong interpolation, exponent SPECULAR_POWER. Why (Thomas,
# 26/11/2026): a POV-Ray-like glossy look; with diffuse light only, the dark surfaces (Tyrian
# purple) looked flat and nearly black. Tested on the acetone HOMO under Xvfb/llvmpipe: about
# the same rendering time; the VTK ambient occlusion (vtkSSAOPass) cut the lobes and drew
# stray lines, the shadow maps (vtkShadowMapPass) gave striped and black faces: not used.
# 0 keeps the former pictures pixel for pixel (the properties are then left untouched).
# The MEP surface is not made glossy: a highlight would hide its colour scale.
SPECULAR_POWER = 40


def _shine(module: Module, specular: float) -> Module:
    """Specular reflections of intensity specular (ImageSettings.specular) on the actor of a
    Mayavi module or glyph."""
    if specular > 0:
        prop = module.actor.property
        prop.interpolation = "phong"
        prop.specular = specular
        prop.specular_power = SPECULAR_POWER
        prop.specular_color = (1.0, 1.0, 1.0)
    return module


def _size(size: tuple[int, int] | None, images: ImageSettings) -> tuple[int, int]:
    """Size (width, height) in pixels of a saved picture: the given one, or that of the settings."""
    return size if size is not None else (images.size, images.size)


def renderer_executable(renderer: str = "vtk", executable: str | None = None) -> str | None:
    """POV-Ray executable for the renderer of the 3D pictures (config output.renderer), or None
    for the VTK pictures: "vtk", or "povray" (the VTK picture is then replaced by its POV-Ray
    rendering, see povray.py). None with a warning when POV-Ray is asked for but not found.
    Formerly set_renderer, which configured the povray module."""
    if renderer != "povray":
        return None
    found = povray.find_executable(executable)
    if found is None:
        messages.warning("output.renderer is povray but no POV-Ray executable was found "
              f"({executable or 'povray in the PATH or the conda environment'}); the pictures are rendered by VTK.")
    return found


def _savefig(figure: Scene, name: str, size: tuple[int, int] | None = None, alpha: bool = False,
             shadows: bool = True, *, images: ImageSettings) -> bool:
    """Saves the figure as name with VTK, then, when output.renderer is povray (images.povray),
    replaces it by the POV-Ray rendering of the same scene and camera (same framing to the pixel,
    so that the labels projected with the VTK camera stay in place). The VTK picture is always
    made first: the render sets the lights exported to POV-Ray, and it stays if POV-Ray fails.
    Returns True when the picture is the POV-Ray one (alpha: transparent background)."""
    mlab.savefig(name, figure=figure, size=_size(size, images))
    messages.debug(f"Picture {os.path.basename(name)} ({'x'.join(map(str, _size(size, images)))} pixels)")
    return povray.save(figure, name, _size(size, images), images.povray, images.povray_threads,
                       alpha=alpha, shadows=shadows)


## Images are drawn on every k-th point of the computation grid (config
## output.image_grid_reduction, ImageSettings.reduction_smooth and reduction_sensitive). The
## values are those already computed: no interpolation, the numerical results keep the full grid.
## "smooth": MO, MEP (and NTO, reduced when computed, see
## generate_visualization.output_nto_images); "sensitive": EDD, transition density (TDEN), Fukui,
## Fdual.


def _reduce_values(values, s):
    """Every k-th point (slices s) of voxel data: one array, or a list of arrays."""
    if values is None:
        return None
    if isinstance(values, (list, tuple)):
        return [np.asarray(v)[s] for v in values]
    values = np.asarray(values)
    return values[(slice(None),) + s] if values.ndim == 4 else values[s]


def _reduced_grid(category):
    """Decorator: take every k-th grid point of X, Y, Z and of the voxel data
    (arguments data, r_data, V_data) before drawing, k being the factor of the
    image category in the settings (keyword images: reduction_smooth or reduction_sensitive).
    Keyword reduction=k overrides it (1 keeps the full grid)."""
    return functools.partial(_reduced_grid_wrap, category)


def _reduced_grid_wrap(category, func):
    """Implementation of the _reduced_grid decorator for func."""
    signature = inspect.signature(func)

    @functools.wraps(func)
    def wrapper(*args, reduction=None, **kwargs):
        """Call func on the reduced grid (keyword reduction=k overrides the category factor)."""
        bound = signature.bind(*args, **kwargs)
        a = bound.arguments
        images = a["images"]
        k = getattr(images, "reduction_" + category) if reduction is None else max(1, int(reduction))
        if k > 1 and all(a.get(n) is not None for n in ("X", "Y", "Z")):
            s = (slice(None, None, k),) * 3
            for n in ("X", "Y", "Z"):
                a[n] = a[n][s]
            for n in ("data", "r_data", "V_data"):
                if n in a:
                    a[n] = _reduce_values(a[n], s)
        return func(*bound.args, **bound.kwargs)
    return wrapper

## No screen
mlab.options.offscreen = True
#mlab.options.offscreen = False

## Initialize visualization details common to all jobs
with open('%s/../utility_services/Atoms_properties.csv' % os.path.dirname(__file__), "r") as f:
    tab = [line.split() for line in f]


# Radius of the bonds (bohr); the atoms are spheres of diameter 0.5 bohr.
# Why tubes of constant radius (24/11/2026): the bonds were cylinder glyphs of mlab.quiver3d,
# which scales the whole glyph, radius included, with the length of the bond vector. Long bonds
# were thick: in CH3I the C-I bond (2.1 A) was twice as thick as the C-H bonds and wider than
# the iodine sphere. The tubes keep one VTK pipeline per colour, as the glyphs did.
BOND_RADIUS = 0.12
ATOM_DIAMETER = 0.5
# Thinner skeleton of the pictures of dipole arrows (_init_scene(thin=True)).
# Why (27/11/2026, Thomas Cauchy): with the usual skeleton, an arrow lying along a bond (the
# transition dipole of S5 of acetone, along C=O) or a short arrow was hidden in the bonds. Tested
# on acetone and HCFClBr: the molecule stays readable with half the bond radius.
THIN_BOND_RADIUS = 0.06
THIN_ATOM_DIAMETER = 0.30


def _init_scene(elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int], thin: bool = False, *,
                images: ImageSettings) -> Scene:
    """New off-screen scene with the molecule: atoms as spheres coloured by element, bonds as
    half tubes coloured like their atom (BOND_RADIUS). Coordinates are converted to bohr,
    the unit of the grids. thin: thinner skeleton (THIN_BOND_RADIUS, THIN_ATOM_DIAMETER), for
    the pictures of dipole arrows.

    Parameters
    ----------
    elements_3D_coords : list of float
        Coordinates (Angstrom), flat or (n, 3).
    atom_pairs : list of (int, int)
        Bonds, both directions (LogData connectivity).
    atoms_Z : list of int
    images : ImageSettings
        Specular intensity of the atoms and bonds.

    Returns
    -------
    mayavi.core.scene.Scene
        The figure, with rendering disabled until it is saved.

    Raises
    ------
    ValueError
        A geometry argument is missing.
    """
      
    if (
      elements_3D_coords == None
      or atom_pairs == None
      or atoms_Z == None
    ):
      raise ValueError(
        "Missing required data to initialize scene: "
        "elements_3D_coords, atom_pairs, and atoms_Z must all be provided."
      )
    
    figure = mlab.figure(bgcolor=(1,1,1), fgcolor=(0,0,0))
    figure.scene.disable_render= True
    geom = np.array(elements_3D_coords).reshape((-1,3))/units.ANGSTROM_PER_BOHR
    atom_nums = np.asarray(atoms_Z)
    color_of = lambda z: tuple(float(x)/255.0 for x in tab[z][3:6])
    ## Draw atoms and bonds. Each mlab call builds its own VTK pipeline (~50 ms), so the
    ## atoms are drawn with one call per element and the half-bonds with one call per
    ## colour instead of one call per atom/bond (same glyphs, identical images).
    ## Requires >=MayaVi-4.6.0
    for z in dict.fromkeys(atom_nums.tolist()):
        p = geom[atom_nums == z]
        _shine(mlab.points3d(p[:, 0], p[:, 1], p[:, 2],
                             figure=figure, mode='sphere', color=color_of(z), resolution=15,
                             scale_factor=THIN_ATOM_DIAMETER if thin else ATOM_DIAMETER), images.specular)
    ## Each bond (i, j) and (j, i) is a half tube from atom i to the middle of the bond, coloured
    ## like atom i. Tubes have the same radius for all bonds (cylinder glyphs scaled with the bond
    ## length made the long bonds, e.g. C-I, thicker than the atoms).
    half_bonds = {}
    for i, j in atom_pairs:
        half_bonds.setdefault(color_of(atom_nums[i]), []).append((i, j))
    for color, pairs in half_bonds.items():
        p1 = geom[[i for i, _ in pairs]]
        p2 = (p1 + geom[[j for _, j in pairs]]) / 2
        points = np.vstack([p1, p2])
        n = len(p1)
        src = mlab.pipeline.scalar_scatter(points[:, 0], points[:, 1], points[:, 2], figure=figure)
        src.mlab_source.dataset.lines = np.column_stack([np.arange(n), np.arange(n) + n])
        src.update()
        tube = mlab.pipeline.tube(src, tube_radius=THIN_BOND_RADIUS if thin else BOND_RADIUS, tube_sides=15)
        _shine(mlab.pipeline.surface(tube, color=color, figure=figure), images.specular)

    return figure

@functools.lru_cache(maxsize=16)
def _cached_views(coords, atoms_Z, atom_pairs, n_views):
    """camera.choose_views on hashable arguments, cached (views_of)."""
    return camera.choose_views(np.array(coords), atoms_Z, atom_pairs, n_views)


# Geometry of the reference log (ImageSettings.reference, made by reference_geometry): the views
# of every other geometry of the same molecule are those of the reference, turned into the frame
# of that geometry.
# Why (27/11/2026, Thomas Cauchy): the views were chosen on each geometry. The S1 and T1
# geometries of acetone are pyramidal at the carbonyl carbon and in another Gaussian standard
# orientation, so their EDD pictures were seen from another side than the topology, the
# orbitals and the vertical EDD of the same report.


def reference_geometry(elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int]
                       ) -> tuple[np.ndarray, AtomPairs, list[int]] | None:
    """(coordinates (n, 3), atom pairs, atomic numbers) of the geometry whose views are used for
    all the pictures of the same molecule (ImageSettings.reference), or None: each geometry then
    gets its own views. Formerly set_reference_geometry, which set a global variable."""
    if elements_3D_coords is None or atoms_Z is None:
        return None
    return (np.asarray(elements_3D_coords, dtype=float).reshape(-1, 3), atom_pairs, [int(z) for z in atoms_Z])


def _own_views(elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int], camera_views: str | int
               ) -> list[camera.View]:
    coords = tuple(np.round(np.asarray(elements_3D_coords, dtype=float).ravel(), 6))
    pairs = tuple(tuple(int(k) for k in p) for p in atom_pairs) if atom_pairs is not None else None
    return _cached_views(coords, tuple(int(z) for z in atoms_Z), pairs, camera_views)


def views_of(elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int], images: ImageSettings
             ) -> list[camera.View]:
    """Camera views of the molecule (utility_services.camera), computed once per geometry, as
    many as images.camera_views allows ("auto", 1 or 2).
    For a geometry of the reference molecule (images.reference: same atoms in the same order),
    the views of the reference geometry turned by the rotation that superimposes the reference
    on it (Kabsch): an excited-state or redox geometry is then seen from the same side as the
    reference."""
    xyz = np.asarray(elements_3D_coords, dtype=float).reshape(-1, 3)
    if images.reference is not None:
        ref_xyz, ref_pairs, ref_Z = images.reference
        if ref_xyz.shape == xyz.shape and ref_Z == [int(z) for z in atoms_Z]:
            rot = kabsch_rotation(ref_xyz, xyz)
            return [camera.View(rot @ v.direction, rot @ v.up, v.reason)
                    for v in _own_views(ref_xyz, ref_pairs, ref_Z, images.camera_views)]
    return _own_views(xyz, atom_pairs, atoms_Z, images.camera_views)


# Margin around the drawn objects in the pictures (1 = touching the border). 1.08 left the
# labels of the topology picture touching the border: their orientation (vtkFollower) is only
# fixed at rendering time, so their bounds are approximate when the camera is placed.
FRAME_MARGIN = 1.12


def fit_camera(figure, view, margin=FRAME_MARGIN):
    """Puts the camera of the figure along view.direction, with view.up vertical, and frames all
    the objects drawn (atoms, iso-surfaces, markers, labels).

    Why the VTK camera is set directly (24/11/2026): the former code called
    mlab.view(azimuth, elevation) with fixed angles. While the rendering of the scene is disabled
    (_init_scene), mlab.view() does not put the camera in the requested direction (measured: the
    direction of projection was (-0.32, -0.27, -0.91) instead of (0.00, -0.45, -0.89)), and
    mlab's automatic zoom fits a bounding sphere, which leaves elongated molecules small. The
    distance is computed here with the perspective, so that the farthest point from the axis
    touches the margin, whatever the depth of the scene."""
    from tvtk.api import tvtk
    from vtk.util.numpy_support import vtk_to_numpy
    renderer = tvtk.to_vtk(figure.scene.renderer)
    points = []
    actors = renderer.GetActors()
    actors.InitTraversal()
    for _ in range(actors.GetNumberOfItems()):
        actor = actors.GetNextActor()
        mapper = actor.GetMapper()
        if mapper is None:
            continue
        mapper.Update()
        if actor.IsA("vtkFollower"):
            # Labels (mlab.text3d): their points are in a local frame, use their world bounds
            b = np.array(actor.GetBounds()).reshape(3, 2)
            points.append(np.array(np.meshgrid(*b, indexing="ij")).reshape(3, -1).T)
            continue
        data = mapper.GetInputAsDataSet()
        if data is not None and data.GetNumberOfPoints():
            points.append(vtk_to_numpy(data.GetPoints().GetData()))
    d = np.asarray(view.direction, dtype=float)
    u = np.asarray(view.up, dtype=float)
    u = (u - (u @ d) * d) / np.linalg.norm(u - (u @ d) * d)
    r = np.cross(u, d)
    if points:
        p = np.concatenate(points)
        x, y, z = p @ r, p @ u, p @ d
    else:
        x = y = z = np.zeros(1)
    xc, yc, zc = (x.min() + x.max()) / 2, (y.min() + y.max()) / 2, (z.min() + z.max()) / 2
    centre = r * xc + u * yc + d * zc
    cam = figure.scene.camera
    # Perspective: the camera is at distance D from the centre along d; a point at height h
    # from the axis and z towards the camera is inside the frame when h <= (D - z) tan(angle/2)
    # / margin. The smallest D that keeps every point inside:
    t = np.tan(np.radians(cam.view_angle) / 2)
    h = np.maximum(np.abs(x - xc), np.abs(y - yc))
    distance = max(np.max((z - zc) + h * margin / t), 1.0)
    cam.focal_point = tuple(centre)
    cam.position = tuple(centre + distance * d)
    cam.view_up = tuple(u)
    renderer.ResetCameraClippingRange()
    return figure


# Labels written on the saved pictures (atom numbers, MEP extrema), in 2D.
# Why (26/11/2026): the former 3D labels (mlab.text3d) had a size that changed with the depth,
# were cut at the border (O2: "O2" half out of the picture, their bounds being taken before they
# turn to the camera), were hidden by the MEP surface or drawn over the atoms. They are now
# written on the picture at the projection of their point, with a fixed size and a white halo,
# on the free side among 8 positions around the point, inside the picture.
LABEL_FONT = 0.032          # height of the labels, fraction of the picture width
LABEL_HALO = 0.15           # width of the white halo, fraction of the label height


def project(points, camera, width, height):
    """Pixel coordinates (x right, y down) of points (n, 3) seen by the VTK camera, and their
    distance in front of it (perspective projection, view_angle = vertical angle)."""
    pos = np.asarray(camera.position, dtype=float)
    f = np.asarray(camera.focal_point, dtype=float) - pos
    f /= np.linalg.norm(f)
    up = np.asarray(camera.view_up, dtype=float)
    r = np.cross(f, up)
    r /= np.linalg.norm(r)
    u = np.cross(r, f)
    v = np.asarray(points, dtype=float).reshape(-1, 3) - pos
    z = v @ f
    t = np.tan(np.radians(camera.view_angle) / 2)
    x_ndc = (v @ r) / (z * t) * height / width
    y_ndc = (v @ u) / (z * t)
    return np.column_stack([(x_ndc + 1) / 2 * width, (1 - y_ndc) / 2 * height]), z


def write_labels(png, labels, avoid=()):
    """Write labels on the picture png: [(x, y, text, (dx, dy), r)], (x, y) the pixel of the
    point, (dx, dy) the preferred side (y up), r the radius (pixels) of the drawn point, which
    the label must clear. avoid: [(x, y, radius)] discs (pixels) the labels should not cover
    (atoms, bonds, markers). Each label takes the free place nearest to its point, preferring
    its side; overlapping another label costs more than covering a bond."""
    if not labels:
        return
    from PIL import Image, ImageDraw, ImageFont
    import matplotlib.font_manager as fm
    image = Image.open(png).convert("RGB")
    W, H = image.size
    size = max(10, int(LABEL_FONT * W))
    font = ImageFont.truetype(fm.findfont("DejaVu Sans"), size)
    halo = max(1, int(LABEL_HALO * size))
    draw = ImageDraw.Draw(image)
    taken = []
    avoid = np.asarray(avoid, dtype=float).reshape(-1, 3)

    def cost(box):
        x0, y0, x1, y1 = box
        if x0 < 2 or y0 < 2 or x1 > W - 2 or y1 > H - 2:
            return np.inf
        c = 3.0 * sum(1 for b in taken if not (x1 < b[0] or b[2] < x0 or y1 < b[1] or b[3] < y0))
        if len(avoid):
            cx = np.clip(avoid[:, 0], x0, x1)
            cy = np.clip(avoid[:, 1], y0, y1)
            c += np.count_nonzero((cx - avoid[:, 0]) ** 2 + (cy - avoid[:, 1]) ** 2 < avoid[:, 2] ** 2)
        return c

    angles = np.radians(np.arange(0, 360, 30))
    for x, y, text, (dx, dy), r in labels:
        l, t_, r_, b_ = draw.textbbox((0, 0), text, font=font, stroke_width=halo)
        w, h = r_ - l, b_ - t_
        prefer = np.arctan2(dy, dx)
        order = sorted(angles, key=lambda a: abs(np.angle(np.exp(1j * (a - prefer)))))
        best = None
        for ring in range(5):
            for rank, a in enumerate(order):
                # distance that clears the drawn point, plus rings further out
                reach = r + 0.15 * size + abs(np.cos(a)) * w / 2 + abs(np.sin(a)) * h / 2 + ring * 0.5 * size
                cx, cy = x + np.cos(a) * reach, y - np.sin(a) * reach
                box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                # small penalties: far from the point, far from the preferred side
                score = cost(box) + 0.2 * ring + 0.02 * rank
                if best is None or score < best[0]:
                    best = (score, box)
            if best[0] < 0.2 * (ring + 1):
                break
        box = best[1]
        taken.append(box)
        draw.text((box[0] - l, box[1] - t_), text, font=font, fill=(0, 0, 0),
                  stroke_width=halo, stroke_fill=(255, 255, 255))
    image.save(png)


def _point_labels(figure, size, points, texts, radius, centre=None, bonds=None, bond_radius=None):
    """Labels for write_labels and discs to avoid, for points (bohr) drawn as spheres of radius
    (bohr) and seen by the camera of the figure: each label prefers the side away from centre
    (default: the middle of the points). bonds: index pairs, whose tubes are also avoided."""
    W, H = size   # resolved by the callers (_size): viz_topology, _save_views_through
    cam = figure.scene.camera
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    px, _ = project(points, cam, W, H)
    up = np.asarray(cam.view_up, dtype=float)
    edge, _ = project(points + radius * up, cam, W, H)
    radii = np.linalg.norm(edge - px, axis=1)
    c = px.mean(axis=0) if centre is None else project(np.atleast_2d(centre), cam, W, H)[0][0]
    labels = []
    for (x, y), text, r in zip(px, texts, radii):
        d = np.array([x - c[0], c[1] - y])
        side = tuple(d / np.linalg.norm(d)) if np.linalg.norm(d) > 1 else (0.7, 0.7)
        labels.append((x, y, text, side, r))
    avoid = [(x, y, r) for (x, y), r in zip(px, radii)]
    if bonds:
        tube = bond_radius or 0.12
        # discs along each bond, about one tube radius apart
        for i, j in {tuple(sorted(b)) for b in bonds}:
            n = max(2, int(np.linalg.norm(points[i] - points[j]) / tube))
            seg = points[i] + np.linspace(0, 1, n)[:, None] * (points[j] - points[i])
            sp, _ = project(seg, cam, W, H)
            e, _ = project(seg + tube * up, cam, W, H)
            avoid += [(x, y, rr) for (x, y), rr in zip(sp, np.linalg.norm(e - sp, axis=1))]
    return labels, avoid


def _save_views(figure: Scene, file_name: str, elements_3D_coords: ArrayLike, atom_pairs: AtomPairs,
                atoms_Z: Sequence[int], size: tuple[int, int] | None = None,
                views: Sequence[camera.View] | None = None, *, images: ImageSettings) -> Scene:
    """Saves the first view as file_name and, when the molecule needs one (camera.choose_views),
    the second view as file_name with "_cam2" before the extension. views: the views to use
    instead of those of the molecule (views_of). images: settings of the pictures."""
    if views is None:
        views = views_of(elements_3D_coords, atom_pairs, atoms_Z, images)
    for k, view in enumerate(views[:2]):
        fit_camera(figure, view)
        _savefig(figure, file_name if k == 0 else second_view(file_name), size, images=images)
    return figure

## Set the Iso contour value for mayavi from a percent
# Choose the % (between 0 to 100) of the positive values to show in picture.
def CalcCutOff(data,IsoContourPercent=30):
    """Positive and negative iso-values that enclose IsoContourPercent % of the integrated
    positive (and negative) values of the data.

    The values of each sign are sorted and accumulated; the iso-value is the one above which
    the largest values hold the requested share. A sign absent from the data (e.g. a 1s
    orbital, the sigma_g orbital of H2) gives None: no surface is drawn for it.

    Parameters
    ----------
    data : numpy.ndarray
    IsoContourPercent : float, optional

    Returns
    -------
    cut_p : float or None
    cut_n : float or None
        Negative iso-value.
    """
    #data are the function values for each voxels. Transforma as a list, sort and select the positive values
    datar = np.asarray(data).ravel()

    def cutoff(values):
        """Iso-value of one sign (absolute values), or None for no values."""
        if values.size == 0:
            return None
        datasort = np.sort(values)
        #cumulative sum of function values, normalize
        cumdatasort = np.cumsum(datasort)
        cumdatasortnorm = cumdatasort/cumdatasort[-1]*100.
        return datasort[cumdatasortnorm>=(100.-IsoContourPercent)][0]

    cut_p = cutoff(datar[datar>0])
    cut_n = cutoff(np.abs(datar[datar<0]))
    # in quchemreport.log (audit point E4, 07/12/2026; the commented print(Cutoffp) before it)
    messages.debug(f"Iso-values enclosing {IsoContourPercent} % of each sign: "
                   + ("none" if cut_p is None else f"+{cut_p:.4g}") + " / "
                   + ("none" if cut_n is None else f"-{cut_n:.4g}"))
    return cut_p, (-cut_n if cut_n is not None else None)


def _iso_surfaces(source: Source, figure: Scene,
                  cutoffs_and_colors: Sequence[tuple[float | None, tuple[float, float, float]]],
                  specular: float) -> list[Module]:
    """Iso-surfaces of source at each (cutoff, color), skipping the None cutoffs (see CalcCutOff),
    with the specular intensity of the settings (ImageSettings.specular)."""
    return [_shine(mlab.pipeline.iso_surface(source, figure=figure, contours=[cut], color=color, opacity=surf_opacity),
                   specular)
            for cut, color in cutoffs_and_colors if cut is not None]
