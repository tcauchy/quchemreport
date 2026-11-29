"""Intensity of the absorption spectra ([science] change of 29/11/2026: units.f_to_eps_peak,
named EPS_FWHM_PER_OSCILLATOR_STRENGTH since step 3a, 2.174e8 inherited from GaussSum, is
0.05 % too low; the exact value is 2.17513e8).

The expected values do not come from QuChemReport:

- the area of a band gives back its oscillator strength, f = K_F * integral(epsilon d nu), with
  K_F = 1000 ln10 m_e c^2 / (pi N_A e^2) computed here from CODATA 2018 (cgs), and the
  oscillator strengths printed in the logs;
- the height of a band is the one of eq. 5 of the Gaussian, Inc. technical note
  (https://gaussian.com/uvvisplot/): 1.3062974e8 f / sigma, sigma being the half-width at 1/e.
"""
import math

import numpy as np
import pytest

from quchemreport.data_enrichment import TD2UVvis
from tests.helpers import read_steps

# CODATA 2018, cgs units
M_E = 9.1093837015e-28                   # g
C = 2.99792458e10                        # cm s-1
N_A = 6.02214076e23                      # mol-1
E = 1.602176634e-19 * 2.99792458e9       # esu (4.80320471e-10)
K_F = 1000 * math.log(10) * M_E * C**2 / (math.pi * N_A * E**2)   # 4.3190e-9 mol L-1 cm2


@pytest.mark.parametrize("relpath, solver", [("gaussian/h2co/TD.log", "gaussian"),
                                             ("orca6/h2co/TD.out", "orca")])
def test_band_areas_give_back_the_oscillator_strengths(relpath, solver):
    """With 2.174e8 the area gave back 0.99948 times the oscillator strengths."""
    es = next(step.results.excited_states for step in read_steps(relpath, solver)
              if step.results.excited_states.et_energies)
    fwhm = 3000.0
    TD2UVvis.set_user_range(None)
    start, end, n = TD2UVvis.spectrum_grid(es.et_energies, fwhm)
    nu, spectrum = TD2UVvis.GaussianSpectrum(start, end, n, es.et_energies,
                                             [TD2UVvis.absorption_heights(es.et_oscs, fwhm)], fwhm)
    # Tolerance 1e-6 (since 4 ln2 is exact, 29/11/2026; 1e-5 before, the rounded 2.7726 narrowing
    # the bands by 2e-6): EPS_FWHM_PER_OSCILLATOR_STRENGTH has 7 digits, and the trapezoidal rule on a 20 cm-1 grid
    # is exact far below that for bands 3000 cm-1 wide.
    assert K_F * np.trapezoid(spectrum[0], nu) == pytest.approx(sum(es.et_oscs), rel=1e-6)


def test_band_height_agrees_with_the_gaussian_technical_note():
    fwhm = 3000.0
    sigma = fwhm / (2 * math.sqrt(math.log(2)))      # half-width at 1/e
    assert TD2UVvis.absorption_heights([1.0], fwhm)[0] == pytest.approx(1.3062974e8 / sigma, rel=1e-6)


def test_band_is_at_half_height_at_half_the_fwhm():
    """By definition of the full width at half maximum. With 4 ln2 rounded to 2.7726 (until
    29/11/2026) the band was at 0.4999986 there: 2.8e-6 too low."""
    centre, fwhm = 30000.0, 3000.0
    nu, spectrum = TD2UVvis.GaussianSpectrum(centre - fwhm / 2, centre + fwhm / 2, 3, [centre], [[1.0]], fwhm)
    assert list(nu) == [28500.0, 30000.0, 31500.0]
    assert spectrum[0][1] == 1.0
    assert spectrum[0][0] == pytest.approx(0.5, rel=1e-12)
    assert spectrum[0][2] == pytest.approx(0.5, rel=1e-12)
