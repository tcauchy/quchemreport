"""Spectra of the excited states: sums of Gaussian bands on a wavenumber grid.

Every transition i, at the wavenumber nu_i, gives a band of shape

    g_i(nu) = exp(-4 ln2 (nu - nu_i)**2 / W**2),

W being the full width at half maximum (output.spectrum_fwhm). The heights of the bands come
from the oscillator strengths (absorption, emission, phosphorescence: absorption_heights) or
from the rotatory strengths (CD, CPL: CD_heights). gaussian_spectrum adds the bands.

Sources of the equations: for the CD bands, Stephens and Harada, Chirality 2010, 22, 229-233
(doi:10.1002/chir.20733), eqs. 1, 2 and 4-6; for the absorption bands, the Gaussian, Inc.
technical note "Creating UV/Visible Plots from the Results of Excited States Calculations"
(https://gaussian.com/uvvisplot/, updated 21/06/2017), eqs. 1-5.

History: until 29/11/2026, gaussian_spectrum, CD_heights and the absorption heights were adapted
from GaussSum (N. M. O'Boyle, A. L. Tenderholt and K. M. Langner, J. Comput. Chem. 2008, 29,
839-845; GNU General Public License version 2 or later): same loops, names and comments
(compared with github.com/gausssum/gausssum, utils.py and electrontrans.py, on 29/11/2026).
They were rewritten from the equations given here, so that the licence of QuChemReport does not
depend on GaussSum's. The arithmetic is kept operation for operation (same constants, same order)
so that the spectra stay bit-identical (checked on 29/11/2026 against the former code on 300
random sets of bands and on the snapshot reports). The constants were
checked against CODATA 2018 at the same time (utility_services/units.py); the factor of the
absorption heights, 0.05 % too low, and the rounded 4 ln 2 were then corrected in separate changes
(units.EPS_FWHM_PER_OSCILLATOR_STRENGTH, FOUR_LN2).
"""

import math
from collections.abc import Sequence

import numpy as np

from quchemreport.utility_services import messages, units

# Grid of the broadened spectra (cm-1)
SPECTRUM_STEP = 20.0
# The spectrum extends this many FWHM beyond the first and last band (3 FWHM: the Gaussian
# is at 1e-11 of its height). Why (26/11/2026): the former rule capped the absorption grid at
# 100000 cm-1 (emission and phosphorescence at 150000), so the curve of O2 stopped at 100 nm
# while its sticks at 125000 cm-1 (80 nm, f = 0.08) were still drawn.
MARGIN_FWHM = 3.0
LOWEST = 1000.0   # cm-1 (10 micrometres): no spectrum below


def spectrum_grid(energies: Sequence[float | None], FWHM: float, range_cm: tuple[float, float] | None
                  ) -> tuple[float, float, int]:
    """Start, end (cm-1) and number of points of a spectrum of the given band energies: every
    band with MARGIN_FWHM widths on both sides, and the user range when it is wider.

    range_cm : (low, high) in cm-1, or None: output.spectrum_range converted
    (settings.SpectrumSettings.range_cm; the global USER_RANGE_CM, set by set_user_range,
    until 02/12/2026)."""
    energies = [e for e in energies if e is not None]
    start = min(energies) - MARGIN_FWHM * FWHM
    end = max(energies) + MARGIN_FWHM * FWHM
    if range_cm is not None:
        start, end = min(start, min(range_cm)), max(end, max(range_cm))
    start = max(LOWEST, math.floor(start / 1000.0) * 1000.0)
    end = math.ceil(end / 1000.0) * 1000.0
    numpts = int(round((end - start) / SPECTRUM_STEP)) + 1
    # in quchemreport.log (audit point E4, 07/12/2026)
    messages.debug(f"Spectrum from {start:.0f} to {end:.0f} cm-1, {numpts} points, FWHM {FWHM:g} cm-1, "
                   f"{len(energies)} band(s)")
    return start, end, numpts

# 4 ln 2: a Gaussian exp(-4 ln2 (nu - nu_i)**2 / W**2) is at half its height at nu_i +- W/2, W
# being the full width at half maximum. Until 29/11/2026 it was rounded to 2.7726 (from GaussSum):
# the bands were narrower by 2e-6 and at 0.4999986 of their height at +-W/2
# (tests/test_spectrum_intensity.py).
FOUR_LN2 = 4 * math.log(2)


def absorption_heights(oscs, FWHM):
    """Heights (molar absorption coefficient at the band maximum, L mol-1 cm-1) of the Gaussian
    bands of transitions of oscillator strengths oscs, for a full width at half maximum FWHM
    (cm-1): f * units.EPS_FWHM_PER_OSCILLATOR_STRENGTH / FWHM (derivation in units.py).

    References
    ----------
    .. [1] Gaussian, Inc., "Creating UV/Visible Plots from the Results of Excited States Calculations",
       https://gaussian.com/uvvisplot/ (updated 21/06/2017), eqs. 1-5 (checked 29/11/2026).
    """
    return [f * units.EPS_FWHM_PER_OSCILLATOR_STRENGTH / FWHM for f in oscs]


def gaussian_spectrum(start, end, numpts, et_energies, heights, FWHM):
    """Sum of Gaussian bands centred on the excitation energies.

    Parameters
    ----------
    start, end : float
        Range of the spectrum (cm-1).
    numpts : int
        Number of points.
    et_energies : list of float
        Energies of the bands (cm-1).
    heights : list of list of float
        One list of band heights per spectrum to compute (e.g. absorption, CD).
    FWHM : float
        Full width at half maximum of the bands (cm-1).

    Returns
    -------
    xvalues : numpy.ndarray
        Wavenumbers (cm-1).
    spectrum : numpy.ndarray
        One row per list of heights.
    """
    nu = np.arange(numpts) * float(end - start) / (numpts - 1) + start
    band_heights = np.asarray(heights, dtype=float).reshape(len(heights), len(et_energies))
    a = -FOUR_LN2 / FWHM**2
    spectrum = np.zeros((len(heights), numpts))
    # One band at a time, added in the order of the transitions, so that every point is the
    # same floating-point sum as before the rewrite. The exponent is computed point by point
    # on scalars, as before: on scalars ** calls the C library's pow, which differs from the
    # array square (d*d) by 1 ulp for about 4 values in 10000, and math.exp differs from
    # numpy.exp by 1 ulp for about 5 % of the arguments (both measured on 29/11/2026, numpy
    # 2.3.5, glibc 2.31). Vectorising either would change the last digit of the spectra.
    for centre, h in zip(et_energies, band_heights.T):
        shape = np.array([math.exp(a * (centre - x)**2) for x in nu])
        spectrum += h[:, None] * shape
    return nu, spectrum


def CD_heights(et_energies, et_rotats, FWHM):
    """Heights of the CD bands (Delta epsilon at the maximum, L mol-1 cm-1) from the rotatory
    strengths.

    Stephens and Harada, Chirality 2010, 22, 229-233. A CD band of Gaussian shape (their eq. 4)

        Delta-eps(nu) = Delta-eps_ext exp(-((nu - nu_i) / D)**2),

    D being half the band width at 1/e of the peak height, has the rotatory strength (their
    eq. 2, which takes 1/nu at the band centre, and eq. 5)

        R_i = units.R_PER_CD_AREA sqrt(pi) Delta-eps_ext D / nu_i,

    hence their eq. 6, used here:

        Delta-eps_ext = nu_i R_i / (units.R_PER_CD_AREA sqrt(pi) D).

    D = W / (2 sqrt(ln 2)) for a full width at half maximum W: the CD bands have the same shape
    as the absorption bands. D is not the standard deviation of the Gaussian but sqrt(2) times it
    (their footnote to eq. 4). GaussSum, from which this code came, cited their eq. 8: the same
    equation with energies instead of wavenumbers.

    Parameters
    ----------
    et_energies : list of float
        Energies (cm-1).
    et_rotats : list of float
        Rotatory strengths (10^-40 erg.esu.cm, as printed by the programs: hence the 1e-40).
    FWHM : float
        Full width at half maximum (cm-1).

    Returns
    -------
    list of float

    References
    ----------
    .. [1] P. J. Stephens, N. Harada, Chirality 2010, 22, 229, doi:10.1002/chir.20733, eqs. 1, 2, 4-6
       (checked 29/11/2026).
    """
    half_width_1e = FWHM / (2 * math.sqrt(math.log(2)))
    scale = 1.0 / (units.R_PER_CD_AREA * math.sqrt(math.pi) * half_width_1e)
    return [scale * r * nu * 1e-40 for r, nu in zip(et_rotats, et_energies)]
