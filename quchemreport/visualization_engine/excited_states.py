"""3D pictures of the excited states: electron density differences, transition densities and
transition dipoles (arrows, legends, points of view along the dipoles).

Moved from visu_mayavi.py, unchanged (step 8 of the review, 04/12/2026).
"""

from collections.abc import Sequence
from mayavi import mlab
import numpy as np
from numpy.typing import ArrayLike
import os
from quchemreport.utility_services import units
from quchemreport.utility_services.naming import spin_letter
from quchemreport.utility_services.parameters import colors
from quchemreport.utility_services.settings import ImageSettings
from quchemreport.utility_services import camera
from quchemreport.visualization_engine.visu_mayavi import (
    AtomPairs,
    CalcCutOff,
    LABEL_HALO,
    _init_scene,
    _iso_surfaces,
    _reduced_grid,
    _save_views,
    _savefig,
    fit_camera,
    views_of)


@_reduced_grid("sensitive")
def viz_EDD(data: Sequence[np.ndarray], X: np.ndarray, Y: np.ndarray, Z: np.ndarray,
            elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int], et_sym: str,
            file_name: str | None = None, labels: Sequence[int] | None = None,
            size: tuple[int, int] | None = None, *, images: ImageSettings) -> None:
    """Pictures of electron density differences of excited states
    (``-EDD-<S|T><n>.png``): electron gain and loss at 30 % (CalcCutOff).

    Parameters
    ----------
    data : list of numpy.ndarray
        Density differences (data_enrichment.transition_densities.TD).
    X, Y, Z : numpy.ndarray
    elements_3D_coords, atom_pairs, atoms_Z :
        See _init_scene.
    et_sym : str
        Symmetry string of the states (S or T in the file names).
    file_name : str, optional
    labels : list, optional
        State numbers in the file names.
    size : tuple of int, optional
    images : ImageSettings
        Settings of the pictures (as viz_MO).
    """

    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    for i, series in enumerate(data):
        Cutoffp, Cutoffn = CalcCutOff(series,IsoContourPercent=30) 
        D_data = mlab.pipeline.scalar_field(X, Y, Z, series, figure=figure)
        surfaces = _iso_surfaces(D_data, figure, [(Cutoffp, images.colors.rgb["EDD"]["positive"]),
                                                  (Cutoffn, images.colors.rgb["EDD"]["negative"])], images.specular)
        if file_name is not None:
            # EDD-S<n> (singlet), EDD-T<n> (triplet), EDD-<n> (other, e.g. unrestricted)
            name = "{}-EDD-{}{}".format(file_name, spin_letter(et_sym), labels[i] if labels is not None else i)
            _save_views(figure, name + ".png", elements_3D_coords, atom_pairs, atoms_Z, size, images=images)
        for module in [D_data] + surfaces:
            module.remove()

    mlab.close()


# Length of the dipole arrows: 1 Debye = 1 bohr (0.53 A), for the ground state dipole (GSDIP)
# and the transition dipoles (ELDIP, given in e.bohr: 1 e.bohr = 2.54 D = 2.54 bohr), so that
# their lengths can be compared on the same picture.
BOHR_PER_DEBYE = 1.0


# Transition dipole pictures (viz_TDIP): 1 e.bohr (2.54 D) = 4 bohr. With the scale of the
# dipole pictures (2.54 bohr per e.bohr), the arrows of HCFClBr (0.06 to 1 e.bohr) were a
# few pixels long (27/11/2026).
TRANSITION_DIPOLE_BOHR_PER_EBOHR = 4.0


# Arrows of constant thickness (bohr): only their length depends on the vector.
# Why (27/11/2026, Thomas Cauchy): the arrow glyph of mlab.quiver3d is scaled as a whole with the
# length of the vector (shaft radius 3 % of the length, tip radius 10 %, tip 35 % of the length):
# a 4 bohr arrow had the thickness of a bond, a 1 bohr arrow was a thread hidden in the skeleton,
# and the magnetic dipole of S1 of HCFClBr (4 bohr, almost along the line of sight) was a wide cone
# hiding the electric one. Same defect as the bond cylinders before 24/11/2026 (BOND_RADIUS).
# A minimum length was rejected (Thomas): the lengths must stay proportional to the vectors; the
# values are written on the picture instead (write_legend).
ARROW_SHAFT_RADIUS = 0.10


ARROW_TIP_RADIUS = 0.25


ARROW_TIP_LENGTH = 0.6


def _arrow(figure, start, vector, color, label=None):
    """Arrow from start along vector (bohr), of constant thickness (ARROW_*), with its label
    just beyond the tip. An arrow shorter than its tip is a cone scaled down with its length;
    a zero vector draws nothing."""
    start, vector = np.asarray(start, dtype=float), np.asarray(vector, dtype=float)
    length = np.linalg.norm(vector)
    if length < 1e-6:
        return
    glyph = mlab.quiver3d(*start, *vector, figure=figure, mode='arrow', scale_factor=1.0, color=color)
    # The glyph is scaled by the length: its dimensions are given as fractions of the length
    source = glyph.glyph.glyph_source.glyph_source
    shrink = min(1.0, length / ARROW_TIP_LENGTH)
    source.tip_length = min(1.0, ARROW_TIP_LENGTH / length)
    source.tip_radius = ARROW_TIP_RADIUS * shrink / length
    source.shaft_radius = ARROW_SHAFT_RADIUS * shrink / length
    source.tip_resolution = source.shaft_resolution = 24
    if label:
        tip = start + vector * (1.0 + 0.3 / max(np.linalg.norm(vector), 1e-6))
        mlab.text3d(*tip, label, color=color, scale=0.3, figure=figure)


@_reduced_grid("sensitive")
def viz_TDEN(data: Sequence[np.ndarray], X: np.ndarray, Y: np.ndarray, Z: np.ndarray,
             elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int], et_sym: str,
             file_name: str | None = None, labels: Sequence[int] | None = None,
             size: tuple[int, int] | None = None, vectors: Sequence | None = None, *, images: ImageSettings) -> None:
    """Pictures of the charge transition density of excited states (``-TDEN-<S|T><n>.png``):
    its positive and negative regions at 30 % (CalcCutOff). The transition dipole is drawn
    beside it (viz_TDIP).

    Parameters
    ----------
    data : list of numpy.ndarray
        Charge transition densities (chiroptics.transition_dipole).
    X, Y, Z, elements_3D_coords, atom_pairs, atoms_Z, et_sym, file_name, labels, size, images :
        As viz_EDD.
    vectors : list, optional
        Arrows of the dipole picture drawn beside it (viz_TDIP): the density is seen from the
        same views (dipole_views).

    Why (27/11/2026, Thomas Cauchy): replaces the overlap pictures (Oif, sum C^2 phi_i phi_a),
    which lost the signs of the amplitudes (see data_enrichment.transition_densities.TD). The
    transition density is what gives the transition dipole, hence the oscillator strength: a
    forbidden transition shows positive and negative regions whose dipoles cancel. The arrow was
    first drawn on the same picture, over the lobes: unreadable, hence the separate picture of
    viz_TDIP.
    """
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, images=images)
    for i, series in enumerate(data):
        Cutoffp, Cutoffn = CalcCutOff(series, IsoContourPercent=30)
        T_data = mlab.pipeline.scalar_field(X, Y, Z, series, figure=figure)
        surfaces = _iso_surfaces(T_data, figure, [(Cutoffp, images.colors.rgb["transition_density"]["positive"]),
                                                  (Cutoffn, images.colors.rgb["transition_density"]["negative"])],
                                 images.specular)
        if file_name is not None:
            name = "{}-TDEN-{}{}".format(file_name, spin_letter(et_sym), labels[i] if labels is not None else i)
            _save_views(figure, name + ".png", elements_3D_coords, atom_pairs, atoms_Z, size,
                        views=dipole_views(views_of(elements_3D_coords, atom_pairs, atoms_Z, images), vectors),
                        images=images)
        for module in [T_data] + surfaces:
            module.remove()
    mlab.close()


# Radius (bohr) of the sphere drawn at the centre of the transition density of a forbidden
# transition (no transition dipole) in viz_TDIP
FORBIDDEN_SPHERE_RADIUS = 0.45


# An arrow within this angle (degrees) of the line of sight cannot be read on the picture: it is
# marked in the legend (towards or away from the viewer) and a second view is added (dipole_views).
# Why (27/11/2026, Thomas Cauchy): the magnetic dipole of S1 of HCFClBr (18 degrees from the line
# of sight) and the electric dipole of S4 of acetone (17 degrees) were seen end-on.
LINE_OF_SIGHT_ANGLE = 30.0


def along_line_of_sight(vector, view):
    """+1 when vector points towards the camera of view within LINE_OF_SIGHT_ANGLE, -1 when it
    points away from it, 0 otherwise (or for a zero vector)."""
    v = np.asarray(vector, dtype=float)
    n = np.linalg.norm(v)
    if n < 1e-12:
        return 0
    c = float(v @ np.asarray(view.direction, dtype=float)) / n
    if abs(c) < np.cos(np.radians(LINE_OF_SIGHT_ANGLE)):
        return 0
    return 1 if c > 0 else -1


# Smallest angle (degrees) between an arrow and the line of sight in the second view added by
# dipole_views; the view is turned from the first one by the smallest of SECOND_VIEW_TURNS that
# reaches it. Why not 90 degrees (27/11/2026): the out-of-plane dipole of S4 of acetone was then
# seen along the plane of the molecule, which was reduced to a line; at 45 degrees the molecule is
# recognized and the arrow keeps 71 % of its length.
SECOND_VIEW_ANGLE = 45.0


SECOND_VIEW_TURNS = (45.0, 60.0, 75.0, 90.0)


def dipole_views(views, vectors):
    """Views of the pictures of dipole arrows (vectors: arrows, None or zero ones ignored).
    The views of the molecule when its first view shows every arrow, or when its second view
    does; otherwise the first view and a second one turned about the vertical or the horizontal
    of the first view by the smallest angle (SECOND_VIEW_TURNS) that puts every arrow at least
    SECOND_VIEW_ANGLE from the line of sight (the most turned one when none does)."""
    vectors = [np.asarray(v, dtype=float) / np.linalg.norm(v) for v in (vectors or []) if v is not None
               and np.linalg.norm(v) > 1e-12]
    if not vectors or not views:
        return views
    hidden = lambda view: any(along_line_of_sight(v, view) for v in vectors)
    if not hidden(views[0]) or (len(views) > 1 and not hidden(views[1])):
        return views
    d = np.asarray(views[0].direction, dtype=float)
    up = np.asarray(views[0].up, dtype=float)
    up = (up - (up @ d) * d) / np.linalg.norm(up - (up @ d) * d)
    right = np.cross(up, d)

    def worst(view):            # smallest angle (degrees) between an arrow and the line of sight
        return min(np.degrees(np.arccos(min(1.0, abs(v @ view.direction)))) for v in vectors)

    best = None
    for turn in SECOND_VIEW_TURNS:
        candidates = [camera.View(camera._rotate(d, axis, sign * turn), camera._rotate(up, axis, sign * turn),
                                  "dipole") for axis in (up, right) for sign in (1, -1)]
        best = max(candidates, key=worst)
        if worst(best) >= SECOND_VIEW_ANGLE:
            break
    return [views[0], best]


# Symbols of the legend for an arrow along the line of sight (physics convention: tip / tail)
TOWARDS_VIEWER, AWAY_FROM_VIEWER = "\u2299", "\u2297"


# Height of the legend (write_legend), fraction of the picture width. Larger than the atom labels
# (LABEL_FONT): the dipole pictures are printed four per row (about 40 mm wide), where 0.032 gave
# 3.6 pt letters.
LEGEND_FONT = 0.06


def write_legend(png, lines):
    """Writes lines [(text, (r, g, b) in 0-1)] in the upper left corner of the picture png, one
    per line, in the font of the labels (write_labels) with a white halo."""
    if not lines:
        return
    from PIL import Image, ImageDraw, ImageFont
    import matplotlib.font_manager as fm
    image = Image.open(png).convert("RGB")
    W = image.size[0]
    size = max(10, int(LEGEND_FONT * W))
    font = ImageFont.truetype(fm.findfont("DejaVu Sans"), size)
    halo = max(1, int(LABEL_HALO * size))
    draw = ImageDraw.Draw(image)
    x = y = int(0.02 * W)
    for text, color in lines:
        fill = tuple(int(round(255 * c)) for c in color)
        draw.text((x, y), text, font=font, fill=fill, stroke_width=halo, stroke_fill=(255, 255, 255))
        y += int(1.3 * size)
    image.save(png)


def dipole_legend(dipole, magnetic, view):
    """Legend of a picture of viz_TDIP: |mu| (e.bohr) and |m| (Bohr magnetons), with the
    symbol of an arrow along the line of sight of view (TOWARDS_VIEWER, AWAY_FROM_VIEWER)."""
    def mark(vector):
        side = along_line_of_sight(vector, view)
        return {1: " " + TOWARDS_VIEWER, -1: " " + AWAY_FROM_VIEWER}.get(side, "")
    if dipole is None:
        lines = [("\u03bc = 0 (forbidden)", colors["ELDIP"])]
    else:
        lines = [(f"\u03bc = {np.linalg.norm(dipole):.3f} e\u00b7a\u2080" + mark(dipole), colors["ELDIP"])]
    if magnetic is not None:
        lines.append((f"m = {np.linalg.norm(magnetic):.3f} \u03bcB" + mark(magnetic), colors["MAGDIP"]))
    return lines


def viz_TDIP(elements_3D_coords: ArrayLike, atom_pairs: AtomPairs, atoms_Z: Sequence[int], et_sym: str,
             dipole: Sequence[float] | None, centre: ArrayLike, magnetic: Sequence[float] | None = None,
             file_name: str | None = None, label: int | None = None, size: tuple[int, int] | None = None, *,
             images: ImageSettings) -> None:
    """Picture of the transition dipoles of one excited state (``-TDIP-<S|T><n>.png``), drawn
    beside its transition density (viz_TDEN, same views: dipole_views), on a thin skeleton:
    the electric transition dipole as a blue arrow centred on the density
    (1 e.bohr = TRANSITION_DIPOLE_BOHR_PER_EBOHR bohr), or a blue sphere for a forbidden
    transition; for a chiral molecule, the magnetic transition dipole as a magenta arrow, with
    the sign that makes the rotatory strength positive for an acute angle between the two
    arrows (chiroptics.transition_dipole). The values are written in the upper left corner
    (dipole_legend), with the arrows along the line of sight marked.

    The magnetic dipole (Bohr magnetons) is drawn with the same number of bohr per unit as the
    electric one (e.bohr): in common units (cgs, or SI with m/c), 1 Bohr magneton = alpha/2 e.bohr,
    so the magnetic arrow is magnified 2/alpha = 274 times relative to the electric one. The
    picture is then quantitative: the dissymmetry factor is g = 4 R / D = (4 / 274) times the
    projection of the magenta arrow on the blue one divided by the length of the blue one.

    Parameters
    ----------
    elements_3D_coords, atom_pairs, atoms_Z, et_sym, file_name, size, images :
        As viz_EDD.
    dipole : list or None
        Electric transition dipole (e.bohr), None for a forbidden transition.
    centre : array
        Centre of the transition density (bohr).
    magnetic : list, optional
        Magnetic transition dipole (Bohr magnetons, as printed by Gaussian in "a.u."), drawn
        when given.
    label : int, optional
        State number in the file name.
    """
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, thin=True, images=images)
    centre = np.asarray(centre, dtype=float)
    if dipole is None:
        mlab.points3d(*centre, scale_factor=2 * FORBIDDEN_SPHERE_RADIUS, resolution=24,
                      color=colors["ELDIP"], figure=figure)
    else:
        vector = np.asarray(dipole, dtype=float) * TRANSITION_DIPOLE_BOHR_PER_EBOHR
        _arrow(figure, centre - vector / 2, vector, colors["ELDIP"])
    if magnetic is not None:
        vector = np.asarray(magnetic, dtype=float) * TRANSITION_DIPOLE_BOHR_PER_EBOHR
        _arrow(figure, centre - vector / 2, vector, colors["MAGDIP"])
    if file_name is not None:
        name = "{}-TDIP-{}{}.png".format(file_name, spin_letter(et_sym), label)
        views = dipole_views(views_of(elements_3D_coords, atom_pairs, atoms_Z, images), [dipole, magnetic])
        root, ext = os.path.splitext(name)
        for k, view in enumerate(views[:2]):
            view_name = name if k == 0 else f"{root}_cam2{ext}"
            fit_camera(figure, view)
            _savefig(figure, view_name, size, images=images)
            write_legend(view_name, dipole_legend(dipole, magnetic, view))
    mlab.close(figure)


def viz_dip(data: dict[str, tuple], elements_3D_coords: ArrayLike, atom_pairs: AtomPairs,
            atoms_Z: Sequence[int], et_sym: str, file_name: str | None = None,
            labels: Sequence[int] | None = None, size: tuple[int, int] | None = None, *, images: ImageSettings) -> None:
    """Picture of dipole arrows (``-DIP-<S|T><n>.png``): ground state dipole (GSDIP, from the
    origin of the program), transition dipole (ELDIP, from the centre of the transition
    density) with the same scale (BOHR_PER_DEBYE), and the charge-transfer arrow (CTDIP, from
    the barycentre of the density lost to that of the density gained: its length is d_CT).

    Parameters
    ----------
    data : dict
        Arrow per type: (end, start) coordinates (bohr); GSDIP in Debye from its origin,
        ELDIP in e.bohr from the centre, CTDIP in bohr.
    elements_3D_coords, atom_pairs, atoms_Z :
        See _init_scene.
    et_sym : str
    file_name : str, optional
    labels : list, optional
        State number (first element).
    size : tuple of int, optional

    Until 27/11/2026: an overlap arrow (OVDIP, see data_enrichment.transition_densities.TD) was
    drawn too, the transition dipole started at the origin of the program and was scaled differently
    from the ground state dipole, and the labels were written at end x scale instead of at the tip
    of the arrows.
    """
    lengths = {"GSDIP": BOHR_PER_DEBYE, "ELDIP": units.DEBYE_PER_EBOHR * BOHR_PER_DEBYE, "CTDIP": 1.0}
    # the charge-transfer arrow takes the EDD gain colour (output.colors)
    arrow_colors = {**colors, "CTDIP": images.colors.rgb["EDD"]["positive"]}
    figure = _init_scene(elements_3D_coords, atom_pairs, atoms_Z, thin=True, images=images)
    for dip_type, (end, start) in data.items():
        if dip_type not in lengths:
            continue
        start = np.asarray(start, dtype=float)
        vector = (np.asarray(end, dtype=float) - start) * lengths[dip_type]
        _arrow(figure, start, vector, arrow_colors[dip_type], dip_type)

    if file_name is not None:
        name = "{}-DIP-{}{}".format(file_name, spin_letter(et_sym), labels[0])
        _save_views(figure, name + ".png", elements_3D_coords, atom_pairs, atoms_Z, size, images=images)

    mlab.clf(figure=figure)
    mlab.close()
