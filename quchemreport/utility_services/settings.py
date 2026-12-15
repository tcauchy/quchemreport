"""Settings of one report, built once from the configuration and passed explicitly.

Why (review step 5, 30/11/2026, finding 2.3): engine.run used to configure seven modules by
changing their global variables (compute.nproc, the image size, specular intensity, camera views,
grid reductions and reference geometry of scene_3d, the POV-Ray executable, the surface
colours of parameters, the spectrum axes of spectrum_plots, the spectrum range of spectra, the
picture folder of generate_report). A second report in the same process inherited what the
first one had set: compute_data changed nproc only when resources.nproc was given, so a report
without it kept the value of the previous one while the console said "(default)"; and a
function could be called with values that nobody had set for it. The settings are now frozen
objects, built by execution_engine.engine.build_settings and given as arguments to the stages
that need them.

The defaults of these classes are those of the former global variables (not those of the YAML
file, which config.py sets); the unit tests build them with ImageSettings(), SpectrumSettings()
or Settings(). The functions that use them take them as a required argument (maintainer's
decision, 02/12/2026; until then they defaulted to these classes, so a forgotten argument drew
or computed silently with the defaults). The values of a report always come from build_settings.
"""

from dataclasses import dataclass, field
from typing import Optional, Tuple

from quchemreport.utility_services.parameters import (DEFAULT_ISOVALUES, DEFAULT_NPROC, DEFAULT_SURFACE_COLORS,
                                                      IMAGE_SIZE, color_name, hex_to_rgb)


@dataclass(frozen=True)
class SurfaceColors:
    """Colours of the iso-surfaces of the 3D pictures and their names in the captions.

    rgb : dict
        kind (MO, EDD, fukui, NTO, transition_density) -> sign (positive, negative) -> (r, g, b) in 0-1.
    names : dict
        Same keys -> name used in the captions of the report.
    """
    rgb: dict
    names: dict


def surface_colors(user: dict | None = None) -> SurfaceColors:
    """Colours of the iso-surfaces: the defaults (parameters.DEFAULT_SURFACE_COLORS), replaced by
    the ones of the YAML.

    user : dict, optional
        kind -> sign -> ((r, g, b), name or None), as given by config Output.colors (None for
        a colour left to its default). Without a name, a colour given by a word ("teal") is
        named by it and a value by color_name.

    Formerly parameters.set_surface_colors, which filled the module dictionaries
    surface_colors and surface_color_names and changed parameters.colors["CTDIP"] (the arrow
    of the charge transfer, drawn with the EDD gain colour in the dipole picture removed on
    06/12/2026).
    """
    user = user or {}
    rgb, names = {}, {}
    for kind, signs in DEFAULT_SURFACE_COLORS.items():
        rgb[kind], names[kind] = {}, {}
        for sign, (hexa, name) in signs.items():
            value, user_name = (user.get(kind) or {}).get(sign) or (None, None)
            if value is None:
                value = hex_to_rgb(hexa)
            elif user_name is None:
                name = name if tuple(value) == hex_to_rgb(hexa) else color_name(value)
            rgb[kind][sign] = tuple(value)
            names[kind][sign] = user_name or name
    return SurfaceColors(rgb, names)


DEFAULT_COLORS = surface_colors()


@dataclass(frozen=True)
class IsovalueRule:
    """Fixed iso-value and bounds of the enclosed share (fractions 0-1) of one kind of picture
    (data_enrichment.isovalues.isovalue)."""
    value: float
    min_share: float
    max_share: float


def isovalue_rules(user: dict | None = None) -> dict:
    """Iso-value rule of each kind of picture (MO, NTO, EDD, transition_density, fukui): the
    defaults (parameters.DEFAULT_ISOVALUES) with the values given in the YAML.

    user : dict, optional
        kind -> {"value", "min_share", "max_share"} (shares as fractions), as given by config
        Output.isovalues (which checks min_share <= max_share after this merge); a missing or
        None entry keeps its default.
    """
    user = user or {}
    rules = {}
    for kind, (value, low, high) in DEFAULT_ISOVALUES.items():
        given = {k: v for k, v in (user.get(kind) or {}).items() if v is not None}
        rules[kind] = IsovalueRule(given.get("value", value), given.get("min_share", low),
                                   given.get("max_share", high))
    return rules


DEFAULT_ISOVALUE_RULES = isovalue_rules()


@dataclass(frozen=True)
class ImageSettings:
    """Settings of the 3D pictures (scene_3d).

    size : side of the square pictures in pixels (output.image_size)
    reduction_smooth, reduction_sensitive : every k-th point of the grid is drawn
        (output.image_grid_reduction and image_grid_reduction_sensitive; see scene_3d._reduced_grid)
    camera_views : "auto", 1 or 2 (output.camera_views)
    specular : intensity 0-1 of the white highlights (output.specular); 0 leaves the VTK
        properties untouched
    povray : POV-Ray executable, or None for the VTK pictures (output.renderer)
    povray_threads : threads of POV-Ray (resources.nproc)
    colors : colours of the iso-surfaces (output.colors)
    isovalues : iso-value rule of each kind of picture (output.isovalues, isovalue_rules)
    reference : geometry of the reference log, (coordinates, atom pairs, atomic numbers), whose
        views are used for every geometry of the same molecule (scene_3d.views_of); None:
        each geometry gets its own views. Set by generate_visualization, not by the YAML.
    """
    size: int = IMAGE_SIZE
    reduction_smooth: int = 1
    reduction_sensitive: int = 1
    camera_views: object = "auto"
    specular: float = 0.0
    povray: Optional[str] = None
    povray_threads: int = 4
    colors: SurfaceColors = DEFAULT_COLORS
    isovalues: dict = field(default_factory=lambda: dict(DEFAULT_ISOVALUE_RULES))
    reference: Optional[tuple] = None

    def __post_init__(self) -> None:
        if self.camera_views not in ("auto", 1, 2):
            raise ValueError(f"camera views must be 'auto', 1 or 2, not {self.camera_views!r}")


@dataclass(frozen=True)
class SpectrumSettings:
    """Axes and range of the spectra (spectrum_plots, spectra).

    axis : main axis, "wavenumber", "energy" or "wavelength" (output.spectrum_axis)
    secondary : unit of the top axis, or None (output.spectrum_secondary_axis, resolved by
        spectrum_units.spectrum_axes)
    range_cm : (low, high) in cm-1 (output.spectrum_range converted), or None (automatic)
    """
    axis: str = "wavenumber"
    secondary: Optional[str] = "wavelength"
    range_cm: Optional[Tuple[float, float]] = None


@dataclass(frozen=True)
class Settings:
    """All the settings of a report.

    nproc : threads of the run (execution_engine.engine.resolve_nproc: resources.nproc, else the cores
        allocated; DEFAULT_NPROC for direct calls)
    images : ImageSettings
    spectra : SpectrumSettings
    """
    nproc: int = DEFAULT_NPROC
    images: ImageSettings = field(default_factory=ImageSettings)
    spectra: SpectrumSettings = field(default_factory=SpectrumSettings)
