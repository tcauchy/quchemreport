"""Names of the units of the spectrum axes (output.spectrum_axis, output.spectrum_secondary_axis).

Moved from visualization_engine.spectrum_plots on 29/11/2026 (review step 4a): config validates the
YAML with unit_name, and importing it from spectrum_plots loaded matplotlib (and the visualization
layer) only to read a YAML file. The drawing part of the units (labels, conversions of the
axes, tick spacings) stays in spectrum_plots.UNITS.
"""

# Names accepted in the YAML file for each unit
UNIT_ALIASES = {"wavenumber": "wavenumber", "cm-1": "wavenumber", "cm^-1": "wavenumber",
                "energy": "energy", "ev": "energy", "wavelength": "wavelength", "nm": "wavelength"}


def unit_name(name):
    """Unit of a spectrum axis from its name in the YAML file (wavenumber or cm-1, energy or
    eV, wavelength or nm); ValueError otherwise."""
    key = str(name).strip().lower()
    if key not in UNIT_ALIASES:
        raise ValueError(f"spectrum axis must be wavenumber (cm-1), energy (eV) or wavelength (nm), not {name!r}")
    return UNIT_ALIASES[key]


def spectrum_axes(axis: str, secondary: str | None = "auto") -> tuple[str, str | None]:
    """Main axis of the spectra and unit of the top axis, (main, top), from the YAML options
    output.spectrum_axis and output.spectrum_secondary_axis: secondary "auto" (nm, or cm-1 when
    the main axis is in nm), a unit, or None / "none" (top = None, no top axis).

    Formerly spectrum_plots.set_spectrum_axis, which stored them in global variables of spectrum_plots
    (review step 5, 02/12/2026: utility_services.settings.SpectrumSettings now holds them).
    """
    main = unit_name(axis)
    if secondary is None or str(secondary).lower() == "none":
        return main, None
    if str(secondary).lower() == "auto":
        return main, ("wavenumber" if main == "wavelength" else "wavelength")
    top = unit_name(secondary)
    if top == main:
        raise ValueError(f"the secondary axis of the spectra must differ from the main one ({main})")
    return main, top
