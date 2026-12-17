"""The emission spectrum is the molar coefficient of stimulated emission (audit finding F-SCI-6, 17/12/2026)."""
import numpy as np
import pytest
from scipy.constants import N_A, c

from quchemreport.data_enrichment import spectra
from quchemreport.utility_services.units import RADIATIVE_RATE_PER_F_CM1_SQUARED
from quchemreport.visualization_engine import spectrum_text

C = c * 100                      # cm/s


def band(fosc, centre, fwhm, half_range=None):
    half_range = half_range or 4 * fwhm
    heights = [spectra.absorption_heights([fosc], fwhm)]
    nu, curve = spectra.gaussian_spectrum(centre - half_range, centre + half_range, 4001, [centre], heights, fwhm)
    return nu, curve


def test_curve_is_the_stimulated_emission_of_the_radiative_rate():
    """Sperber et al. 1988, eq. 1: sigma = lambda^4 E(lambda) / (8 pi c tau_rad), E in photons per unit of wavelength, of
    area 1, from the rate of the report (Strickler-Berg). Narrow band, as both formulas assume; the curve of the report
    comes from the absorption formula, which knows nothing of the rate."""
    fosc, centre = 0.5, 25000.0
    nu, curve = band(fosc, centre, 10.0)
    k_r = RADIATIVE_RATE_PER_F_CM1_SQUARED * fosc * centre ** 2
    wavelength = 1 / nu                                                    # cm
    photons = curve[0] / curve[0].max() * nu ** 2                         # per cm-1, then per cm of wavelength
    emission = photons * nu ** 2
    emission = emission / abs(np.trapezoid(emission, wavelength))
    sigma = wavelength ** 4 * emission * k_r / (8 * np.pi * C)
    assert sigma * N_A / (1000 * np.log(10)) == pytest.approx(curve[0], rel=1e-5)


def test_text_file_keeps_the_shape_of_a_weak_emission(tmp_path):
    nu, curve = band(0.0007, 25180.0, 3000.0)                             # acetone S1: maximum 51
    spectrum_text.textfile_emission(nu, curve, file_name=str(tmp_path / "a-"))
    path = tmp_path / "a-UV-Emi-Spectrum.txt"
    assert "Epsilon_em (L.mol-1.cm-1)" in path.read_text().splitlines()[0]
    assert np.loadtxt(path, skiprows=1)[:, 2] == pytest.approx(curve[0], abs=0.0051)


def test_absorption_text_file_keeps_the_shape_of_a_weak_band(tmp_path):
    nu, curve = band(0.0007, 35900.0, 3000.0)
    spectrum_text.textfile_absorption(nu, curve, file_name=str(tmp_path / "a-"))
    assert np.loadtxt(tmp_path / "a-UV-Abso-Spectrum.txt", skiprows=1)[:, 2] == pytest.approx(curve[0], abs=0.0051)


def test_text_file_with_cpl(tmp_path):
    nu, curve = band(0.0014, 24229.0, 3000.0)
    spectrum_text.textfile_emission_and_CPL(nu, curve, 0.1 * curve, file_name=str(tmp_path / "a-"), CDother=None, gauge="velocity")
    path = tmp_path / "a-UV-Abso-CD-Emi-Spectrum.txt"
    assert "Epsilon_em (L.mol-1.cm-1)  Delta-Epsilon_em (L.mol-1.cm-1, R(velocity))" in path.read_text().splitlines()[0]
    rows = np.loadtxt(path, skiprows=1)
    assert rows[:, 2] == pytest.approx(curve[0], abs=0.0051) and rows[:, 3] == pytest.approx(0.1 * curve[0], abs=0.0051)
