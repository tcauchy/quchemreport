## -*- encoding: utf-8 -*-

## Conversion factors 

"""Conversion factors and functions between units.

Names read ``<unit>_to_<unit>``: multiply by the factor to convert from the first unit to the
second (e.g. Eh_to_eV). ``a0_to_A`` and ``a0_to_pm`` are the Bohr radius in Angstrom and in
picometres.
"""

import numpy as np


def wnb2nm(x):
    # TODO : TO CHECK (CHECK IF CORRECT, RAISE AN ERROR IF 0 STOP THE EXEC)
    # Remplace zeros by NaN to avoid division by zero
    """Wavenumber (cm-1) to wavelength (nm); zeros give NaN instead of a division by zero
    (the secondary wavelength axis of the spectra may evaluate 0).
    """
    x = np.array(x, dtype=float)
    X = np.where(x == 0, np.nan, x)
    
    # x in wavenumber (cm-1), returns the equivalent in nanometers
    return 10000000.0 / X

## Hartree to eV conversion factor
Eh_to_eV = 27.21138505

## Hartree to cm-1 conversion factor
Eh_to_cm_1 = 219474.6313702

## Hartree to Kcal.mol^-1 conversion factor
Eh_to_Kcal_mol = 627.510

## A.U. to Debye conversion factor
ea0_to_D = 0.393430307

## eA (electron*Angstrom) to Debye conversion factor
eA_to_D = 0.2081943

## Bohr radius in Angstrom: multiply a length in bohr by a0_to_A to get Angstrom, divide a length
## in Angstrom by it to get bohr. (Named A_to_a0 until 24/11/2026, a misleading name: all its
## uses already converted in this direction.)
a0_to_A = 0.52917721092

## Bohr radius in picometres: multiply a length in bohr by a0_to_pm to get pm (formerly pm_to_a0)
a0_to_pm = a0_to_A*100

## Nanometers to wavenumber conversion
nm_to_wnb = 10000000.0



## Gaussian band of an electronic transition: molar absorption coefficient at the maximum
## (L mol-1 cm-1) = f * f_to_eps_peak / FWHM (cm-1), f being the oscillator strength. From
## f = 4.3190e-9 * integral of epsilon over the wavenumber (1000 ln10 me c^2 / (pi NA e^2), cgs)
## and the area of a Gaussian band, epsilon_max * FWHM * sqrt(pi / (4 ln 2)): 2.1751272e8 with
## CODATA 2018. Same value from eq. 5 of the Gaussian, Inc. technical note
## (https://gaussian.com/uvvisplot/): 1.3062974e8 f / sigma, sigma = FWHM / (2 sqrt(ln 2)) being
## the half-width at 1/e, gives 2.1751278e8.
## Until 29/11/2026 the value was 2.174e8, taken from GaussSum: 0.05 % too low (probably the area
## factor 1.0645 rounded to 1.065: 1 / (4.319e-9 * 1.065) = 2.1740e8), so every absorption,
## emission and phosphorescence epsilon was 0.05 % too low (tests/test_spectrum_intensity.py).
f_to_eps_peak = 2.175127e8

## Rotatory strength (cgs, esu^2 cm^2) = R_to_cd_area * integral of Delta-epsilon / wavenumber
## over the CD band: Stephens and Harada, Chirality 2010, 22, 229, eq. 1. Their eq. 1a gives the
## constant, 3 h c 10^3 ln10 / (32 pi^3 NA) = 2.29648e-39 (CODATA after 2003), and keeps
## 2.296e-39, the 2.297e-39 of some articles being outdated. CODATA 2018 also gives 2.29648e-39
## (computed on 29/11/2026).
R_to_cd_area = 2.296e-39
