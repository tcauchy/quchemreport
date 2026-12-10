"""Axes of the spectra (range, units, top axis, dark states) and the notes beside them (dark
states, no CD spectrum for an achiral molecule).

Moved from tests/test_report_review_27.py (review of the acetone POV-Ray report, 27/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
import numpy as np
import pytest

from quchemreport.utility_services.spectrum_units import unit_name


def _spectrum_axes(energies, foscs, axis, tmp_path, user=None, top="auto", markers=False):
    """Main and top axes of a spectrum drawn by spectrum_plots.spectrum_figure (FWHM 3000 cm-1):
    limits of the main axis, top ticks (None without a top axis), and with markers=True the
    positions of the dark-state circles."""
    import matplotlib.pyplot as plt
    from quchemreport.data_enrichment import spectra
    from quchemreport.visualization_engine import spectrum_plots as vp
    from quchemreport.utility_services.settings import SpectrumSettings
    from quchemreport.utility_services.spectrum_units import spectrum_axes
    spectrum_settings = SpectrumSettings(*spectrum_axes(axis, top), range_cm=user)
    try:
        start, end, n = spectra.spectrum_grid(energies, 3000.0, user)
        x, spec = spectra.gaussian_spectrum(start, end, n, energies, [foscs], 3000.0)
        close = vp.plt.close
        vp.plt.close = lambda *a, **k: None
        try:
            vp.spectrum_figure(x, spec[0], energies, foscs, "eps", "f", str(tmp_path / "s.png"), spectra=spectrum_settings)
            fig = plt.gcf()
        finally:
            vp.plt.close = close
        lo, hi = sorted(fig.axes[1].get_xlim())
        children = fig.axes[0].child_axes
        ticks = [float(t) for t in children[0].get_xticks()] if children else None
        circles = [float(v) for line in fig.axes[1].get_lines() if line.get_marker() == "o" for v in line.get_xdata()]
        plt.close(fig)
        return (lo, hi, ticks, circles) if markers else (lo, hi, ticks)
    finally:
        pass


def test_spectrum_of_a_near_infrared_band(tmp_path):
    """A band at 9000 cm-1: the axis stays above the start of the grid (the margins of
    matplotlib put it below zero, and the top axis asked for 1e14 tick candidates)."""
    lo, hi, top = _spectrum_axes([9000, 15000, 30000], [1.2, 0.3, 0.5], "wavenumber", tmp_path)
    assert lo >= 1000 and hi > 30000 and 3 <= len(top) <= 12


@pytest.mark.parametrize("axis", ["wavenumber", "wavelength"])
def test_spectrum_range_is_where_something_is_visible(tmp_path, axis):
    """Both axes are cut to the visible curve and sticks with a 10 % margin: one band fills
    most of the axis (42 % on the wavenumber axis before)."""
    lo, hi, _ = _spectrum_axes([20000], [0.5], axis, tmp_path)
    band = (15000, 25000) if axis == "wavenumber" else (400, 667)
    assert lo > band[0] - 0.25 * (band[1] - band[0]) and hi < band[1] + 0.25 * (band[1] - band[0])
    assert lo < 20000 < hi if axis == "wavenumber" else lo < 500 < hi


def test_narrow_user_range_gets_finer_top_ticks(tmp_path):
    """400-420 nm on the wavelength axis: finer cm-1 ticks when the round ones are too few."""
    _, _, top = _spectrum_axes([24000, 25000], [0.5, 0.2], "wavelength", tmp_path, user=(1e7 / 420, 1e7 / 400))
    assert len(top) >= 3


@pytest.mark.parametrize("axis, top", [("eV", "nm"), ("nm", "eV"), ("cm-1", "eV"), ("energy", "none")])
def test_spectrum_axis_combinations(tmp_path, axis, top):
    """Main axis in cm-1, eV or nm, top axis in another unit or none (Thomas Cauchy, 27/11/2026)."""
    from quchemreport.visualization_engine import spectrum_plots as vp
    lo, hi, ticks = _spectrum_axes([20000, 30000], [0.5, 0.3], axis, tmp_path, top=top)
    band = sorted(vp.UNITS[unit_name(axis)]["from_cm"](np.array([20000.0, 30000.0])))
    assert lo < band[0] and hi > band[1]
    assert ticks is None if top == "none" else len(ticks) >= 3


def test_low_dark_state_is_shown_high_one_is_not(tmp_path):
    """A dark state below the visible bands keeps the axis down to it (open circle); a dark state
    above them does not widen the axis (the states above the last computed one are unknown)."""
    lo, hi, _, circles = _spectrum_axes([22000, 36000, 40000, 70000], [0.0, 0.4, 0.2, 0.0], "wavenumber",
                                        tmp_path, markers=True)
    assert lo < 22000 < hi < 70000
    assert circles == [22000.0]


def test_spectrum_axis_names():
    from quchemreport.visualization_engine import spectrum_plots as vp
    assert [unit_name(n) for n in ("cm-1", "eV", "NM", "energy")] == ["wavenumber", "energy", "wavelength", "energy"]
    with pytest.raises(ValueError):
        unit_name("Hz")
    from quchemreport.utility_services.spectrum_units import spectrum_axes
    with pytest.raises(ValueError):
        spectrum_axes("nm", "wavelength")
    assert spectrum_axes("nm") == ("wavelength", "wavenumber")
    assert spectrum_axes("eV") == ("energy", "wavelength")
    assert vp.to_cm("eV", [1.0])[0] == pytest.approx(8065.544, abs=1e-3)


def test_dark_states_note():
    from quchemreport.report_generator import excited_states
    assert excited_states.dark_states_note([0.5, 0.2]) == ""
    assert "Open circles" in excited_states.dark_states_note([0.0, 0.5]) and excited_states.dark_states_note(None) == ""


def test_no_cd_spectrum_for_an_achiral_molecule():
    """No CD or CPL spectrum for an achiral molecule, a sentence instead (Thomas Cauchy,
    27/11/2026); chirality from the geometry since 06/12/2026 (tests/test_chirality.py)."""
    from types import SimpleNamespace
    from quchemreport.report_generator import excited_states
    def data(distance, chiroptical, rot):
        return SimpleNamespace(
            derived=SimpleNamespace(excited_states=SimpleNamespace(
                mirror_distance=[distance], chiroptical=[chiroptical],
                largest_rotatory_strength=[max(map(abs, rot)) if rot else None])),
            results=SimpleNamespace(excited_states=SimpleNamespace(et_rot=[rot])))
    note = excited_states.chiroptical_note(data(3e-4, False, [0.0001, -0.0004]), 0, "circular dichroism", "TD.log")
    assert note.startswith("No circular dichroism spectrum") and "TD.log" in note and "superimposable" in note
    assert "numerical noise" not in note                       # every |R| below 1e-3: nothing to explain
    assert "up to 4.2" in excited_states.chiroptical_note(data(3e-4, False, [4.19]), 0, "circular dichroism", "TD.log")
    assert excited_states.chiroptical_note(data(1.2, True, [0.0, -13.56]), 0, "circular dichroism", "TD.log") == ""
    assert excited_states.chiroptical_note(data(None, None, None), 0, "circular dichroism", "TD.log") == ""
