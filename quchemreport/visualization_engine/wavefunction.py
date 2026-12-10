"""3D pictures of the wavefunction: molecular orbitals, and the molecular electrostatic potential
on the molecular surface with its extrema (opaque surface, skeleton drawn through it).

Moved from scene_3d.py, unchanged (step 8 of the review, 04/12/2026).
"""

from collections.abc import Sequence
from mayavi import mlab
from mayavi.core.scene import Scene
import numpy as np
from numpy.typing import ArrayLike
import os
from quchemreport.utility_services import units
from quchemreport.data_enrichment import mep_surface
from quchemreport.data_enrichment.isovalues import PICTURE_GRID, cutoffs
from quchemreport.utility_services.computed_data import Isovalue
from quchemreport.utility_services.settings import ImageSettings
from quchemreport.visualization_engine.scene_3d import (
    AtomPairs,
    _init_scene,
    _iso_surfaces,
    _point_labels,
    _reduced_grid,
    _save_views,
    _savefig,
    _size,
    fit_camera,
    project,
    views_of,
    write_labels)
from quchemreport.utility_services.naming import second_view
from quchemreport.visualization_engine import written


# Opacity of the skeleton drawn over the opaque MEP surface (see _save_views_through).
# 0.5 and 0.7 were compared on H2CO and CH3I; 0.6 keeps the colours of the surface readable.
SKELETON_THROUGH = 0.6


def _save_views_through(figure: Scene, file_name: str, elements_3D_coords: ArrayLike, atom_pairs: AtomPairs,
                        atoms_Z: Sequence[int], size: tuple[int, int] | None = None,
                        alpha: float = SKELETON_THROUGH, extrema: list[dict] | None = None, *,
                        images: ImageSettings) -> Scene:
    """As _save_views, for an opaque surface hiding the molecule: the skeleton (atoms and bonds),
    rendered alone with the same camera, is drawn over the picture with the opacity alpha, so
    that the positions of the atoms stay visible through the surface ("X-ray" view).

    Why not a translucent surface (tests of 24/11/2026, MEP of H2CO, turbo colours):
      - the off-screen rendering (xvfb, software OpenGL) washes out translucent surfaces: mean
        colour saturation of the surface 0.64 when opaque, but only 0.16-0.20 with an opacity of
        0.75, where about 0.48 is expected;
      - neither the colour map (the former pictures, with Mayavi's default map, were as pale),
        nor the lighting (ambient, diffuse, no lighting), nor back-face culling change this;
      - with depth peeling (the VTK method for translucency) the surface disappears entirely.
    Compositing the two pictures gives the expected translucency over the atoms, with the true
    colours elsewhere. If the pictures are ever rendered on a GPU or on screen, translucency may
    be tried again, comparing the colour saturation of the surface with the opaque picture.

    The skeleton is rendered on a magenta background: on a white one, the white hydrogens were
    taken for the background and drawn as crescents. Its atoms are all drawn over the surface,
    including those behind it (the price of the X-ray view)."""
    size = _size(size, images)
    views = views_of(elements_3D_coords, atom_pairs, atoms_Z, images)
    skeleton = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    # Magenta background: the white hydrogens must not be taken for the background
    skeleton.scene.background = (1.0, 0.0, 1.0)
    for k, view in enumerate(views[:2]):
        name = file_name if k == 0 else second_view(file_name)
        fit_camera(figure, view)
        # no cast shadow: those of the extrema markers looked like dark MEP values
        _savefig(figure, name, size, shadows=False, images=images)
        _composite_overlay(figure, skeleton, name, size, alpha, images)
        labels, avoid = _extrema_labels(figure, size, extrema, name)
        write_labels(name, labels, avoid)
    mlab.close(skeleton)
    return figure


def _composite_overlay(figure: Scene, overlay: Scene, name: str, size: tuple[int, int], alpha: float,
                       images: ImageSettings) -> None:
    """Draws the scene overlay over the saved picture name of figure, with the camera of figure
    and opacity alpha: what overlay holds stays visible through the surfaces of figure.

    The overlay is rendered on a magenta background with VTK (on a white one, white hydrogens
    were taken for the background), or with a transparent background with POV-Ray (+UA: the
    anti-aliased edges of a colour key would leave a magenta fringe)."""
    import matplotlib.image as mpimg
    root, ext = os.path.splitext(name)
    cam, cam2 = figure.scene.camera, overlay.scene.camera
    cam2.position, cam2.focal_point = cam.position, cam.focal_point
    cam2.view_up, cam2.view_angle = cam.view_up, cam.view_angle
    overlay.scene.renderer.reset_camera_clipping_range()
    overlay_file = f"{root}_overlay{ext}"
    through_povray = _savefig(overlay, overlay_file, size, alpha=True, shadows=False, images=images)
    picture = mpimg.imread(name)[..., :3]
    overlay_rgba = mpimg.imread(overlay_file)
    drawn_rgb = overlay_rgba[..., :3]
    os.remove(overlay_file)
    written.forget(overlay_file)         # temporary: not a picture of the report
    if through_povray and overlay_rgba.shape[-1] == 4 and drawn_rgb.shape == picture.shape:
        drawn = alpha * overlay_rgba[..., 3:4]
        mpimg.imsave(name, np.clip(drawn * drawn_rgb + (1 - drawn) * picture, 0, 1))
    elif drawn_rgb.shape == picture.shape:
        background = (drawn_rgb[..., 0] > 0.9) & (drawn_rgb[..., 1] < 0.1) & (drawn_rgb[..., 2] > 0.9)
        drawn = (~background)[..., None]
        mpimg.imsave(name, np.clip(np.where(drawn, alpha * drawn_rgb + (1 - alpha) * picture, picture), 0, 1))


@_reduced_grid(PICTURE_GRID["MO"])
def viz_MO(data: np.ndarray, X: np.ndarray, Y: np.ndarray, Z: np.ndarray, elements_3D_coords: ArrayLike,
           atom_pairs: AtomPairs, atoms_Z: Sequence[int], file_names: Sequence[str] | None = None,
           size: tuple[int, int] | None = None, kind: str = "MO", *, isovalues: Sequence[Isovalue],
           images: ImageSettings) -> dict[str, Isovalue]:
    """Pictures of molecular orbitals (naming.mo_picture, nto_picture), positive and negative lobes at
    the common iso-value +/-c given for each (rule of images.isovalues[kind], data_enrichment.isovalues;
    until 08/12/2026 the iso-values enclosing 20 % of the sum of each sign).

    Parameters
    ----------
    data : numpy.ndarray
        One grid per orbital (orbitals_on_grid.MOs_on_grid).
    X, Y, Z : numpy.ndarray
        Grid (bohr).
    elements_3D_coords, atom_pairs, atoms_Z :
        Geometry, bonds and atomic numbers (see _init_scene).
    file_names : list of str, optional
        Path of the picture of each orbital (naming.mo_picture, naming.nto_picture); until
        04/12/2026 a path prefix and the labels of the orbitals (step 9 of the review).
    size : tuple of int, optional
    kind : str, optional
        Colours and iso-value rule of the lobes: those of "MO" (default) or "NTO" in images.colors
        and images.isovalues (output.colors, output.isovalues).
    isovalues : list of Isovalue
        Iso-value of each orbital, computed on the drawn grid (data_enrichment.isovalues; computed
        here until 09/12/2026, audit point E1).
    images : ImageSettings
        Settings of the pictures (size, grid reduction, views, specular, renderer, colours).

    Returns
    -------
    dict
        File name (without folder) of each picture -> its iso-value (for the captions).
    """
    
    # Skip if missing data
    if (
      data is None
      or X is None
      or Y is None
      or Z is None
      or elements_3D_coords is None
      or atom_pairs is None
      or atoms_Z is None
    ):
      return {}

    drawn = {}
    lobes = images.colors.rgb[kind]
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    for i, series in enumerate(data):
        iso = isovalues[i]
        Cutoffp, Cutoffn = cutoffs(series, iso)
        MO_data = mlab.pipeline.scalar_field(X, Y, Z, series, figure=figure)
        surfaces = _iso_surfaces(MO_data, figure, [(Cutoffp, lobes["positive"]), (Cutoffn, lobes["negative"])],
                                 images.specular)
        if file_names is not None:
            _save_views(figure, file_names[i], elements_3D_coords, atom_pairs, atoms_Z, size,
                        images=images)
            drawn[os.path.basename(file_names[i])] = iso
        for module in [MO_data] + surfaces:
            module.remove()
    mlab.close()
    return drawn


# Turbo colour map, 256 entries (r, g, b in 0-1). Table copied from Google's turbo_colormap.py,
# whose notice is kept below as its Apache 2.0 licence requires:
# Copyright 2019 Google LLC.
# SPDX-License-Identifier: Apache-2.0
# Author: Anton Mikhailov
TURBO = np.array([[0.18995,0.07176,0.23217],[0.19483,0.08339,0.26149],[0.19956,0.09498,0.29024],[0.20415,0.10652,0.31844],[0.20860,0.11802,0.34607],[0.21291,0.12947,0.37314],[0.21708,0.14087,0.39964],[0.22111,0.15223,0.42558],[0.22500,0.16354,0.45096],[0.22875,0.17481,0.47578],[0.23236,0.18603,0.50004],[0.23582,0.19720,0.52373],[0.23915,0.20833,0.54686],[0.24234,0.21941,0.56942],[0.24539,0.23044,0.59142],[0.24830,0.24143,0.61286],[0.25107,0.25237,0.63374],[0.25369,0.26327,0.65406],[0.25618,0.27412,0.67381],[0.25853,0.28492,0.69300],[0.26074,0.29568,0.71162],[0.26280,0.30639,0.72968],[0.26473,0.31706,0.74718],[0.26652,0.32768,0.76412],[0.26816,0.33825,0.78050],[0.26967,0.34878,0.79631],[0.27103,0.35926,0.81156],[0.27226,0.36970,0.82624],[0.27334,0.38008,0.84037],[0.27429,0.39043,0.85393],[0.27509,0.40072,0.86692],[0.27576,0.41097,0.87936],[0.27628,0.42118,0.89123],[0.27667,0.43134,0.90254],[0.27691,0.44145,0.91328],[0.27701,0.45152,0.92347],[0.27698,0.46153,0.93309],[0.27680,0.47151,0.94214],[0.27648,0.48144,0.95064],[0.27603,0.49132,0.95857],[0.27543,0.50115,0.96594],[0.27469,0.51094,0.97275],[0.27381,0.52069,0.97899],[0.27273,0.53040,0.98461],[0.27106,0.54015,0.98930],[0.26878,0.54995,0.99303],[0.26592,0.55979,0.99583],[0.26252,0.56967,0.99773],[0.25862,0.57958,0.99876],[0.25425,0.58950,0.99896],[0.24946,0.59943,0.99835],[0.24427,0.60937,0.99697],[0.23874,0.61931,0.99485],[0.23288,0.62923,0.99202],[0.22676,0.63913,0.98851],[0.22039,0.64901,0.98436],[0.21382,0.65886,0.97959],[0.20708,0.66866,0.97423],[0.20021,0.67842,0.96833],[0.19326,0.68812,0.96190],[0.18625,0.69775,0.95498],[0.17923,0.70732,0.94761],[0.17223,0.71680,0.93981],[0.16529,0.72620,0.93161],[0.15844,0.73551,0.92305],[0.15173,0.74472,0.91416],[0.14519,0.75381,0.90496],[0.13886,0.76279,0.89550],[0.13278,0.77165,0.88580],[0.12698,0.78037,0.87590],[0.12151,0.78896,0.86581],[0.11639,0.79740,0.85559],[0.11167,0.80569,0.84525],[0.10738,0.81381,0.83484],[0.10357,0.82177,0.82437],[0.10026,0.82955,0.81389],[0.09750,0.83714,0.80342],[0.09532,0.84455,0.79299],[0.09377,0.85175,0.78264],[0.09287,0.85875,0.77240],[0.09267,0.86554,0.76230],[0.09320,0.87211,0.75237],[0.09451,0.87844,0.74265],[0.09662,0.88454,0.73316],[0.09958,0.89040,0.72393],[0.10342,0.89600,0.71500],[0.10815,0.90142,0.70599],[0.11374,0.90673,0.69651],[0.12014,0.91193,0.68660],[0.12733,0.91701,0.67627],[0.13526,0.92197,0.66556],[0.14391,0.92680,0.65448],[0.15323,0.93151,0.64308],[0.16319,0.93609,0.63137],[0.17377,0.94053,0.61938],[0.18491,0.94484,0.60713],[0.19659,0.94901,0.59466],[0.20877,0.95304,0.58199],[0.22142,0.95692,0.56914],[0.23449,0.96065,0.55614],[0.24797,0.96423,0.54303],[0.26180,0.96765,0.52981],[0.27597,0.97092,0.51653],[0.29042,0.97403,0.50321],[0.30513,0.97697,0.48987],[0.32006,0.97974,0.47654],[0.33517,0.98234,0.46325],[0.35043,0.98477,0.45002],[0.36581,0.98702,0.43688],[0.38127,0.98909,0.42386],[0.39678,0.99098,0.41098],[0.41229,0.99268,0.39826],[0.42778,0.99419,0.38575],[0.44321,0.99551,0.37345],[0.45854,0.99663,0.36140],[0.47375,0.99755,0.34963],[0.48879,0.99828,0.33816],[0.50362,0.99879,0.32701],[0.51822,0.99910,0.31622],[0.53255,0.99919,0.30581],[0.54658,0.99907,0.29581],[0.56026,0.99873,0.28623],[0.57357,0.99817,0.27712],[0.58646,0.99739,0.26849],[0.59891,0.99638,0.26038],[0.61088,0.99514,0.25280],[0.62233,0.99366,0.24579],[0.63323,0.99195,0.23937],[0.64362,0.98999,0.23356],[0.65394,0.98775,0.22835],[0.66428,0.98524,0.22370],[0.67462,0.98246,0.21960],[0.68494,0.97941,0.21602],[0.69525,0.97610,0.21294],[0.70553,0.97255,0.21032],[0.71577,0.96875,0.20815],[0.72596,0.96470,0.20640],[0.73610,0.96043,0.20504],[0.74617,0.95593,0.20406],[0.75617,0.95121,0.20343],[0.76608,0.94627,0.20311],[0.77591,0.94113,0.20310],[0.78563,0.93579,0.20336],[0.79524,0.93025,0.20386],[0.80473,0.92452,0.20459],[0.81410,0.91861,0.20552],[0.82333,0.91253,0.20663],[0.83241,0.90627,0.20788],[0.84133,0.89986,0.20926],[0.85010,0.89328,0.21074],[0.85868,0.88655,0.21230],[0.86709,0.87968,0.21391],[0.87530,0.87267,0.21555],[0.88331,0.86553,0.21719],[0.89112,0.85826,0.21880],[0.89870,0.85087,0.22038],[0.90605,0.84337,0.22188],[0.91317,0.83576,0.22328],[0.92004,0.82806,0.22456],[0.92666,0.82025,0.22570],[0.93301,0.81236,0.22667],[0.93909,0.80439,0.22744],[0.94489,0.79634,0.22800],[0.95039,0.78823,0.22831],[0.95560,0.78005,0.22836],[0.96049,0.77181,0.22811],[0.96507,0.76352,0.22754],[0.96931,0.75519,0.22663],[0.97323,0.74682,0.22536],[0.97679,0.73842,0.22369],[0.98000,0.73000,0.22161],[0.98289,0.72140,0.21918],[0.98549,0.71250,0.21650],[0.98781,0.70330,0.21358],[0.98986,0.69382,0.21043],[0.99163,0.68408,0.20706],[0.99314,0.67408,0.20348],[0.99438,0.66386,0.19971],[0.99535,0.65341,0.19577],[0.99607,0.64277,0.19165],[0.99654,0.63193,0.18738],[0.99675,0.62093,0.18297],[0.99672,0.60977,0.17842],[0.99644,0.59846,0.17376],[0.99593,0.58703,0.16899],[0.99517,0.57549,0.16412],[0.99419,0.56386,0.15918],[0.99297,0.55214,0.15417],[0.99153,0.54036,0.14910],[0.98987,0.52854,0.14398],[0.98799,0.51667,0.13883],[0.98590,0.50479,0.13367],[0.98360,0.49291,0.12849],[0.98108,0.48104,0.12332],[0.97837,0.46920,0.11817],[0.97545,0.45740,0.11305],[0.97234,0.44565,0.10797],[0.96904,0.43399,0.10294],[0.96555,0.42241,0.09798],[0.96187,0.41093,0.09310],[0.95801,0.39958,0.08831],[0.95398,0.38836,0.08362],[0.94977,0.37729,0.07905],[0.94538,0.36638,0.07461],[0.94084,0.35566,0.07031],[0.93612,0.34513,0.06616],[0.93125,0.33482,0.06218],[0.92623,0.32473,0.05837],[0.92105,0.31489,0.05475],[0.91572,0.30530,0.05134],[0.91024,0.29599,0.04814],[0.90463,0.28696,0.04516],[0.89888,0.27824,0.04243],[0.89298,0.26981,0.03993],[0.88691,0.26152,0.03753],[0.88066,0.25334,0.03521],[0.87422,0.24526,0.03297],[0.86760,0.23730,0.03082],[0.86079,0.22945,0.02875],[0.85380,0.22170,0.02677],[0.84662,0.21407,0.02487],[0.83926,0.20654,0.02305],[0.83172,0.19912,0.02131],[0.82399,0.19182,0.01966],[0.81608,0.18462,0.01809],[0.80799,0.17753,0.01660],[0.79971,0.17055,0.01520],[0.79125,0.16368,0.01387],[0.78260,0.15693,0.01264],[0.77377,0.15028,0.01148],[0.76476,0.14374,0.01041],[0.75556,0.13731,0.00942],[0.74617,0.13098,0.00851],[0.73661,0.12477,0.00769],[0.72686,0.11867,0.00695],[0.71692,0.11268,0.00629],[0.70680,0.10680,0.00571],[0.69650,0.10102,0.00522],[0.68602,0.09536,0.00481],[0.67535,0.08980,0.00449],[0.66449,0.08436,0.00424],[0.65345,0.07902,0.00408],[0.64223,0.07380,0.00401],[0.63082,0.06868,0.00401],[0.61923,0.06367,0.00410],[0.60746,0.05878,0.00427],[0.59550,0.05399,0.00453],[0.58336,0.04931,0.00486],[0.57103,0.04474,0.00529],[0.55852,0.04028,0.00579],[0.54583,0.03593,0.00638],[0.53295,0.03169,0.00705],[0.51989,0.02756,0.00780],[0.50664,0.02354,0.00863],[0.49321,0.01963,0.00955],[0.47960,0.01583,0.01055]])


# Colour table given to VTK: it must be uint8 with 4 components (r, g, b, alpha in 0-255).
# Until 24/11/2026 the turbo map was given as floats with 3 components: VTK refused it
# ("Number of components in given table (3) is incorrect, it should have 4") and silently kept
# Mayavi's default colour map, so the MEP pictures never used the turbo map.
TURBO_TABLE = np.column_stack([np.round(TURBO * 255), np.full(len(TURBO), 255)]).astype(np.uint8)


# Default half-width of the fixed colour scale of the MEP pictures (hartree/e), used when no
# range is given (neutral molecule); the reports use mep_surface.color_range(charge).
MEP_COLOR_RANGE = mep_surface.COLOR_RANGE_NEUTRAL


def mep_colorbar(file_name, color_range, width=6.0):
    """Horizontal colour bar of the MEP pictures, in kcal/mol (red negative, blue positive)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    kcal = color_range * units.KCAL_MOL_PER_HARTREE
    fig, ax = plt.subplots(figsize=(width, 0.85))
    ax.imshow(np.linspace(-kcal, kcal, 512)[None, :], aspect="auto", cmap=ListedColormap(TURBO[::-1]),
              extent=(-kcal, kcal, 0, 1), vmin=-kcal, vmax=kcal)
    ax.set_yticks([])
    ticks = np.linspace(-kcal, kcal, 5)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:+.0f}" if abs(t) > 1e-9 else "0" for t in ticks])
    ax.set_xlabel("MEP on the surface (kcal/mol); values beyond the scale take the end colours", fontsize=8)
    fig.tight_layout()
    fig.savefig(file_name, dpi=200)
    written.record(file_name)
    plt.close(fig)


# Markers of the MEP surface extrema: offset outwards from the surface so that the opaque
# surface does not hide them (bohr), sphere diameter and label size (bohr). 0.35 bohr was
# enough with the former translucent surface; with the opaque one, drawn on a coarser grid
# (output.image_grid_reduction), markers and numbers were half hidden.
EXTREMA_OFFSET = 0.7


EXTREMA_MARKER_SIZE = 0.45


def _marker_position(ext):
    """Position (bohr) of the marker of an extremum, outside the surface."""
    return np.asarray(ext.position, dtype=float) + EXTREMA_OFFSET * np.asarray(ext.direction, dtype=float)


# A marker is numbered when it is seen: the picture shows its colour (black, white or grey,
# spread of the RGB components below this), not the saturated colours of the surface.
# Why: a test on the orientation of the surface (outward direction towards the camera) left
# the markers standing out at the edge of the surface without a number (HCFClBr, 26/11/2026).
EXTREMA_SEEN_SPREAD = 0.2


def _extrema_labels(figure, size, extrema, picture):
    """Labels (write_labels) of the markers seen in the picture (file): the numbers of the
    markers hidden by the surface are not written."""
    if not extrema:
        return [], []
    import matplotlib.image as mpimg
    image = mpimg.imread(picture)[..., :3]
    H, W = image.shape[:2]
    points = np.array([_marker_position(e) for e in extrema])
    px, _ = project(points, figure.scene.camera, W, H)
    seen = []
    for number, (x, y) in enumerate(px, start=1):
        i, j = int(round(y)), int(round(x))
        if not (1 <= i < H - 1 and 1 <= j < W - 1):
            continue
        rgb = image[i - 1:i + 2, j - 1:j + 2].reshape(-1, 3).mean(axis=0)
        if rgb.max() - rgb.min() < EXTREMA_SEEN_SPREAD:
            seen.append(number - 1)
    if not seen:
        return [], []
    # equivalent extrema (mep_surface) share the number of their group, that of the table
    texts = [str(extrema[k].group) for k in seen]
    return _point_labels(figure, size, points[seen], texts, EXTREMA_MARKER_SIZE / 2)


def _draw_extrema(figure, extrema):
    """Markers of the MEP extrema: white spheres for the minima, black spheres for the maxima,
    one per member of a group of equivalent extrema; their numbers (those of the groups in the
    report table) are written by _extrema_labels."""
    if not extrema:
        return
    for number, ext in enumerate(extrema, start=1):
        p = _marker_position(ext)
        color = (1.0, 1.0, 1.0) if ext.kind == "min" else (0.0, 0.0, 0.0)
        mlab.points3d(p[0], p[1], p[2], figure=figure, mode="sphere", color=color,
                      resolution=12, scale_factor=EXTREMA_MARKER_SIZE)


@_reduced_grid("smooth")
def viz_MEP(r_data: np.ndarray, V_data: np.ndarray, X: np.ndarray, Y: np.ndarray, Z: np.ndarray,
                  elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int],
                  file_name: str | None = None, colorbar_file_name: str | None = None,
                  size: tuple[int, int] | None = None, isovalue: float = mep_surface.MEP_SURFACE_ISOVALUE, extrema: list[dict] | None = None,
                  color_range: float | None = None, *, images: ImageSettings) -> None:
    """Picture of the molecular electrostatic potential mapped on a density isosurface
    (naming.mep_picture) and its colour bar (naming.mep_colorbar_picture).

    Parameters
    ----------
    r_data : numpy.ndarray
        Electron density on the grid (data_enrichment.electrostatic_potential.MEP_on_grid).
    V_data : numpy.ndarray
        MEP on the grid (hartree/e).
    X, Y, Z : numpy.ndarray
        Grid (bohr).
    elements_3D_coords, atom_pairs, atoms_Z :
        See _init_scene.
    file_name, colorbar_file_name : str, optional
        Paths of the picture and of its colour bar (naming.mep_picture, mep_colorbar_picture).
    size : tuple of int, optional
    isovalue : float, optional
        Density of the isosurface (e-/bohr3), mep_surface.MEP_SURFACE_ISOVALUE (0.001) by default.
    extrema : list of dict, optional
        Local extrema of the MEP on that surface (mep_surface), drawn as numbered markers:
        white spheres for the minima, black ones for the maxima.
    color_range : float, optional
        Half-width of the symmetric colour scale (hartree/e); MEP_COLOR_RANGE by default.
    images : ImageSettings
        Settings of the pictures (as viz_MO; the MEP surface itself is not made glossy).
    """
    
    # Skip if missing data
    if (
      r_data is None
      or V_data is None
      or X is None
      or Y is None
      or Z is None
      or elements_3D_coords is None
      or atom_pairs is None
      or atoms_Z is None
    ):
      return

    # Choices of 24/11/2026 (with Thomas Cauchy):
    #  - one picture with a fixed, symmetric colour scale, the same for all the compounds of the
    #    same charge (mep_surface.color_range), so that pictures can be compared; the former
    #    second picture with an automatic scale was dropped, since the exact values of the
    #    extrema are now given by the numbered markers and the table of the report;
    #  - red for the negative MEP, green around zero, blue for the positive MEP (usual
    #    convention): the turbo map is applied to -V;
    #  - surface 0.001 e-/bohr3 (Bader's van der Waals surface, as Murray-Politzer and Multiwfn);
    #  - opaque surface with the skeleton composited over it (_save_views_through: translucent
    #    surfaces are washed out by the off-screen rendering);
    #  - smooth normals: without them the triangles of the opaque surface show.
    if color_range is None:
        color_range = MEP_COLOR_RANGE
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    src = mlab.pipeline.scalar_field(X, Y, Z, r_data, figure=figure)
    src.image_data.point_data.add_array((-V_data).T.ravel())
    src.image_data.point_data.get_array(1).name = "potential"
    src.update()
    density = mlab.pipeline.set_active_attribute(src, figure=figure, point_scalars="scalar")
    contour = mlab.pipeline.contour(density, figure=figure)
    contour.filter.contours = [isovalue]
    potential = mlab.pipeline.set_active_attribute(contour, figure=figure, point_scalars="potential")
    # Smooth shading of the opaque surface (otherwise its triangles show)
    smooth = mlab.pipeline.poly_data_normals(potential, figure=figure)
    smooth.filter.splitting = False
    surf = mlab.pipeline.surface(smooth, figure=figure, opacity=1.0, vmin=-color_range, vmax=color_range)
    surf.module_manager.scalar_lut_manager.lut.table = TURBO_TABLE
    _draw_extrema(figure, extrema)
    if file_name is not None:
        _save_views_through(figure, file_name, elements_3D_coords, atom_pairs, atoms_Z, size,
                            extrema=extrema, images=images)
        mep_colorbar(colorbar_file_name, color_range)
    mlab.close(figure)
