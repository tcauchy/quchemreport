## -*- encoding: utf-8 -*-

"""Default parameters of the computations and pictures.

GRID_STEP is the step of the grids (bohr) and GRID_MARGIN their margin around the atoms. The
defaults of YAML options and the thresholds used by several modules are written here once
(review step 3c, 29/11/2026; before, each was repeated in two to four modules): SPECTRUM_FWHM,
SELECTION_BAND_SHARE, SELECTION_MAX_STATES, DEFAULT_NPROC, IMAGE_SIZE, ISC_WINDOW_EV,
CHIRAL_ROTATORY_STRENGTH, SAME_GEOMETRY_ATOL. surface_colors the colours of the iso-surfaces
(output.colors overrides them, set_surface_colors), colors those of the other surfaces and of the
dipole arrows, scale the scale factors of the arrows. The camera views are chosen from the
geometry (visualization_engine/camera.py).
"""


## Default parameters

## Grids of the orbitals, densities and potentials (bohr). Named obk_step and obk_extand until
## 29/11/2026 (orbkit, the former grid engine, whose defaults they were).
# Step of the regular grid (spacing of the cubic voxels)
GRID_STEP = 0.075
# Margin of the grid around the atoms (the box of the atoms is enlarged by GRID_MARGIN on each side)
GRID_MARGIN = 5

## Defaults of YAML options (config.py takes them as its defaults; the code uses them when a
## model has no configuration, as in some tests)

# Full width at half maximum of the Gaussian bands of the spectra (cm-1): output.spectrum_fwhm.
# Formerly parameters.FWHM (3000, an integer: the same values) and a literal 3000.0 in config
# and state_selection.relevant_states.
SPECTRUM_FWHM = 3000.0
# Selection of the excited states, mode relevant (output.excited_states.selection): smallest
# maximum of a band, as a share of the largest maximum of the same spectrum (20 %: decision of
# Thomas Cauchy, 27/11/2026; 5 to 20 % change the selection by one state at most on the
# calibration molecules), and largest number of states kept, not the number of computed
# states (15, Thomas Cauchy, 27/11/2026: 10 was too small with absorption, CD, singlets and
# triplets). Formerly written in config, compute.select_excited_states_indices and
# state_selection.relevant_states.
SELECTION_BAND_SHARE = 0.20
SELECTION_MAX_STATES = 15
# Threads of the grid computations when resources.nproc is omitted (the former default of
# QuChemReport). Formerly a literal 20 in compute, engine and generate_visualization.
DEFAULT_NPROC = 20
# Side of the (square) 3D images in pixels, output.image_size: 1200 px = 360 dpi in an 8.5 cm
# column. Formerly img_width and img_height here (always equal) and a literal in config.
IMAGE_SIZE = 1200

## Thresholds used by several modules

# Intersystem crossing: triplets within this energy above S1 (eV) are taken as reachable from
# it, by the selection of the states (data_enrichment.state_selection, with a spin-orbit
# coupling of at least SOC_MIN_CM) and in the Jablonski-Perrin diagram (visu_plots). Not
# calibrated: 0.3 eV is about the usual energy window of El-Sayed's rules. Formerly
# state_selection.SOC_WINDOW_EV and visu_plots.ISC_WINDOW.
ISC_WINDOW_EV = 0.3
# A molecule is taken as chiral (CD and CPL spectra, magnetic transition dipoles) when one of
# its states has a rotatory strength above this (10^-40 cgs; Gaussian prints about 4e-4 for
# achiral molecules); below it, the rotatory strengths are numerical noise and the selection
# of the states ignores them. Known error 1.14 (docs/known_errors.md): the noise of ORCA exceeds
# it (up to 5 for acetone), to be fixed by a geometric test. Formerly
# compute.CHIRAL_ROTATORY_STRENGTH and state_selection.ROT_NOISE.
CHIRAL_ROTATORY_STRENGTH = 1.0e-3
# Two models have the same geometry for the grids (the grids of one are drawn with the atoms of
# the other, and a TD log is used with the orbitals of the reference) when no coordinate differs
# by more than this (Angstrom, same orientation): quality_check_engine.conformity.same_geometry
# and compute (TD logs read with the reference orbitals). The geometry tables of the report use
# a looser tolerance, generate_report.SAME_GEOMETRY_TOL (5e-4 A: they print 4 decimals), for
# another purpose: not repeating a table that would print the same numbers.
SAME_GEOMETRY_ATOL = 1e-4


## Mayavi parameters
# Camera views: chosen from the geometry, see visualization_engine/camera.py

# isosurface opacity
surf_opacity = 1

# Colours of the dipole arrows (visu_mayavi.viz_dip, viz_TDEN); the iso-surfaces use
# surface_colors below. Their lengths: visu_mayavi.BOHR_PER_DEBYE. The overlap surface and
# arrow (Oif, OVDIP) were removed on 27/11/2026 (replaced by the transition density).
colors = {"CTDIP" : (0.0, 0.5, 0.5), #Charge transfer dipole: the EDD gain colour (set_surface_colors)
          "GSDIP" : (0.1, 0.1, 0.1),
          "ELDIP" : (0, 0.6, 1),
          "VELDIP" : (0.6, 1, 0.2),
          "MAGDIP" : (1, 0.2, 0.6),
          }

# Colours of the iso-surfaces of the 3D pictures, positive and negative parts, as "#RRGGBB";
# output.colors in the YAML overrides them (set_surface_colors). The names are those of the
# captions of the report and of docs/report.md.
#  - MO: positive and negative lobes (the former colors["OM"] and colors["NEG"]).
#  - EDD: electron gain (excited electron) and loss (hole); the charge-transfer dipole arrow
#    (colors["CTDIP"]) takes the gain colour.
#  - fukui: F+, F- and the dual descriptor (positive: electrophilic for F+ and the dual,
#    nucleophilic for F-; negative: nucleophilic for the dual).
#  - NTO: the two phases of the hole and electron orbitals. Green #0D872E and gold #F2A60D until
#    26/11/2026, replaced because they merge for red-green colour-blind readers: CIEDE2000
#    difference between them 45 in normal vision but 18 for protanopia and 27 for deuteranopia
#    (Machado 2009 simulation, severity 1). The blue-grey of the oleron map (Crameri) and the
#    cream differ mainly in lightness and stay at 44-47 in the four visions.
# Negative surfaces of MO, EDD, fukui and NTO: cream #FFEBDC instead of almost white (#F2E6ED,
# fukui #F2F2F2), so
# that a small lobe is not taken for a hydrogen (pure white spheres, Atoms_properties.csv):
# CIEDE2000 to white 9.9 instead of 8.2, 8.4-10.4 for colour-blind readers instead of 4.6-7.8.
# #FFF3F0 (asked first) was closer to white (5.6) and looked like the hydrogens. Pairs with
# the cream: MO 64-77, EDD 34-48, NTO 44-47 in the four visions (26/11/2026).
# Hexadecimal values: the former tuples (0.4, 0, 0.235)... moved by less than 0.002.
# MO positive: Tyrian purple (#66023C in the usual tables).
DEFAULT_SURFACE_COLORS = {
    "MO":    {"positive": ("#66003C", "purple"), "negative": ("#FFEBDC", "cream")},
    "EDD":   {"positive": ("#008080", "blue"),   "negative": ("#FFEBDC", "cream")},
    "fukui": {"positive": ("#008080", "blue"),   "negative": ("#FFEBDC", "cream")},
    "NTO":   {"positive": ("#5B6A8F", "blue-grey"), "negative": ("#FFEBDC", "cream")},
    # charge transition density (compute.transition_dipole): the orange of the former overlap
    # pictures (Oif), with the cream of the other negative surfaces
    "transition_density": {"positive": ("#F28000", "orange"), "negative": ("#FFEBDC", "cream")},
}


def hex_to_rgb(value):
    """(r, g, b) in 0-1 of "#RRGGBB"."""
    return tuple(int(value[i:i + 2], 16) / 255.0 for i in (1, 3, 5))


def color_name(rgb):
    """Plain English name of a colour (r, g, b in 0-1) for the captions, when the YAML gives
    a colour by its value only: grey levels by lightness, otherwise the hue (HLS) with "light",
    "dark" or "greyish". Coarse on purpose: a caption needs "pink" or "dark blue", not a
    shade; output.colors.<kind>.<sign>_name gives an exact name."""
    import colorsys
    hue, light, sat = colorsys.rgb_to_hls(*rgb)
    if max(rgb) - min(rgb) < 0.08:
        return next(name for limit, name in ((0.15, "black"), (0.3, "dark grey"), (0.6, "grey"),
                                             (0.85, "light grey"), (1.01, "white")) if light < limit)
    base = next(name for limit, name in _HUES if hue * 360 < limit)
    if base == "red" and light > 0.7:
        base = "pink"
    elif base == "pink" and light < 0.45:
        base = "purple"
    if base in ("orange", "yellow") and light > 0.9:
        return "cream"
    shade = "light " if light > 0.75 else "dark " if light < 0.3 else ""
    return shade + ("greyish " if sat < 0.3 else "") + base


# Upper limits of the hues (degrees) of color_name
_HUES = ((15, "red"), (40, "orange"), (65, "yellow"), (160, "green"), (200, "teal"),
         (250, "blue"), (290, "purple"), (345, "pink"), (361, "red"))


# Current colours (r, g, b in 0-1) and caption names: kind -> sign -> value
surface_colors = {}
surface_color_names = {}


def set_surface_colors(user=None):
    """Colours of the iso-surfaces: the defaults, replaced by the ones of the YAML.

    user : dict, optional
        kind -> sign -> ((r, g, b), name or None), as given by config Output.colors (None for
        a colour left to its default). Without a name, a colour given by a word ("teal") is
        named by it and a value by color_name.
    """
    user = user or {}
    for kind, signs in DEFAULT_SURFACE_COLORS.items():
        surface_colors[kind], surface_color_names[kind] = {}, {}
        for sign, (hexa, name) in signs.items():
            rgb, user_name = (user.get(kind) or {}).get(sign) or (None, None)
            if rgb is None:
                rgb = hex_to_rgb(hexa)
            elif user_name is None:
                name = name if tuple(rgb) == hex_to_rgb(hexa) else color_name(rgb)
            surface_colors[kind][sign] = tuple(rgb)
            surface_color_names[kind][sign] = user_name or name
    colors["CTDIP"] = surface_colors["EDD"]["positive"]


set_surface_colors()

# TODO : 
THRESHOLD_IR_INTENSITIES = 50.0
