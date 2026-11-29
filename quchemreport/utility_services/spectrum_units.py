"""Names of the units of the spectrum axes (output.spectrum_axis, output.spectrum_secondary_axis).

Moved from visualization_engine.visu_plots on 29/11/2026 (review step 4a): config validates the
YAML with unit_name, and importing it from visu_plots loaded matplotlib (and the visualization
layer) only to read a YAML file. The drawing part of the units (labels, conversions of the
axes, tick spacings) stays in visu_plots.UNITS.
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
