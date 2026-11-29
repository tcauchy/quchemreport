## -*- encoding: utf-8 -*-
"""Physical constants and conversion factors: the only place where they are written.

Names (decision of 29/11/2026, review step 3a): a conversion factor is called ``X_PER_Y``, the
number of X in one Y, so that a value in Y is multiplied by it to get X (EV_PER_HARTREE: an
energy in hartree times EV_PER_HARTREE is in eV). The former names ``a_to_b`` were ambiguous
and one was reversed: ``ea0_to_D`` (0.3934) converted Debye to e.bohr, not e.bohr to Debye.
CM1 stands for cm-1 (wavenumber). A physical constant is called ``NAME_IN_UNIT``.

Where the values come from, and why some of them still differ:
- step 3a (29/11/2026) gathered here the constants written in ten modules, each with the value
  it had, so that the results stay identical to the bit. A few constants therefore exist in two
  or three roundings; the extra ones carry their value in their name (CM1_PER_EV_8065_544) and
  are unified in step 3b.
- Step 3b (to come) applies one rule, approved by the maintainer on 29/11/2026: a factor that
  undoes a conversion made by cclib is cclib's own factor (cclib.parser.utils.convertor; cclib
  turns the energies of the log into eV with 27.21138505 and into cm-1 with 219474.6313708), so
  that the values of the log are recovered exactly; every other factor comes from a single
  CODATA set (2022 proposed). Using a CODATA value to undo cclib's conversion would move the
  total energy of acetone (192.9 Eh) by 8e-6 Eh, its fifth decimal.
- The conversions that undo cclib's are not written here: they call cclib's convertor
  (parser_engine.scanlog._hartree).
"""

import numpy as np

## Lengths

## Angstrom in one bohr (Bohr radius, CODATA 2010): a length in bohr times ANGSTROM_PER_BOHR is
## in Angstrom; a length in Angstrom divided by it is in bohr. Named a0_to_A until 29/11/2026
## (A_to_a0 until 24/11/2026); also scanlog.CstBohr2Ang and molecule_graph.BOHR_TO_ANGSTROM,
## same value.
ANGSTROM_PER_BOHR = 0.52917721092

## Picometres in one bohr (formerly a0_to_pm, pm_to_a0 until 24/11/2026)
PM_PER_BOHR = ANGSTROM_PER_BOHR*100

## Bohr in one Angstrom used by the QMCkl grids: the factor of orbkit, the former grid engine (a0
## derived from the CODATA 2014 e, me, hbar and eps0: 0.5291772105 A), kept when QMCkl replaced
## orbkit so that the grids stay identical. It differs from 1 / ANGSTROM_PER_BOHR by 7e-10
## (relative); unified in step 3b. Formerly qmckl_backend.ANGSTROM_TO_BOHR.
BOHR_PER_ANGSTROM_ORBKIT = 1.8897261259693365

## Nanometres in one centimetre: wavelength (nm) = NM_PER_CM / wavenumber (cm-1), and the
## reverse. Exact. Formerly units.nm_to_wnb and the literal 1e7 in five places.
NM_PER_CM = 10000000.0


def wnb2nm(x):
    """Wavenumber (cm-1) to wavelength (nm); zeros give NaN instead of a division by zero
    (the secondary wavelength axis of the spectra may evaluate 0).
    """
    x = np.array(x, dtype=float)
    X = np.where(x == 0, np.nan, x)
    return NM_PER_CM / X


## Energies

## eV in one hartree (CODATA 2010), for the electron affinity and the ionization potential of
## the conceptual DFT indices (calc_orb). Formerly Eh_to_eV. Same value as cclib's factor.
EV_PER_HARTREE = 27.21138505

## cm-1 in one hartree, for the energies of the excited states (cm-1, from cclib) turned back
## into hartree in the velocity-gauge rotatory strengths (compute). Formerly compute.CM_TO_HARTREE
## (its inverse). units.Eh_to_cm_1 (219474.6313702) and scanlog.CstHartree2cm1 (219474.6313708,
## cclib's) were not used and were removed (29/11/2026).
CM1_PER_HARTREE = 219474.6313705
HARTREE_PER_CM1 = 1.0 / CM1_PER_HARTREE

## kcal/mol in one hartree, for the MEP values and the entropy of the report (formerly
## Eh_to_Kcal_mol). KCAL_MOL_PER_HARTREE_627_509: the rounding used by the thresholds of the MEP
## extrema (mep_surface.PROMINENCE_MIN, EQUIVALENT_TOL); unified in step 3b (exact value
## 627.50947).
KCAL_MOL_PER_HARTREE = 627.510
KCAL_MOL_PER_HARTREE_627_509 = 627.509

## cm-1 in one eV (CODATA 2018: 8065.543937), for the energy axis of the spectra
## (visu_plots.UNITS, formerly visu_plots.EV_PER_CM). Two other roundings, unified in step 3b:
## 8065.544 for the levels of the Jablonski-Perrin diagram (formerly visu_plots.CM_TO_EV) and the
## energies in eV of the spin-orbit tables of the report; 8065.54 for the intersystem-crossing
## window of the selection of states (formerly state_selection.EV_TO_CM).
CM1_PER_EV = 8065.543937
EV_PER_CM1 = 1.0 / CM1_PER_EV
CM1_PER_EV_8065_544 = 8065.544
EV_PER_CM1_8065_544 = 1.0 / CM1_PER_EV_8065_544
CM1_PER_EV_8065_54 = 8065.54

## Dipoles

## e.bohr in one Debye: a dipole in e.bohr divided by EBOHR_PER_DEBYE is in Debye. Formerly
## ea0_to_D, a reversed name (calc_orb divided by it, visu_mayavi took its inverse). The unused
## eA_to_D (0.2081943, also reversed: e.A in one Debye) was removed (29/11/2026).
EBOHR_PER_DEBYE = 0.393430307
## Debye in one e.bohr, for the length of the transition dipole arrows (formerly
## visu_mayavi.EBOHR_TO_DEBYE)
DEBYE_PER_EBOHR = 1.0 / EBOHR_PER_DEBYE

## Rotatory and dipole strengths (cgs, as printed by Gaussian and ORCA: 10^-40 erg.esu.cm/G and
## 10^-40 esu^2 cm^2): 1 e.bohr = 2.541746e-18 esu.cm and 1 Bohr magneton = 9.2740101e-21 erg/G,
## so that a transition dipole of 1 e.bohr parallel to a magnetic one of 1 Bohr magneton gives
## R = 235.72 (the factor of Gaussian's "R(length) = -235.7 mu.m"), and D = |mu|^2 = 1 (e.bohr)^2
## gives 64604.7. ESU_CM_PER_EBOHR is the same quantity as 1e-18 / EBOHR_PER_DEBYE with
## another rounding (2.5417463e-18); unified in step 3b. Formerly compute.EBOHR_CGS,
## BOHR_MAGNETON_CGS, ROTATORY_UNIT and DIPOLE_STRENGTH_UNIT.
ESU_CM_PER_EBOHR = 2.541746e-18
ERG_PER_GAUSS_PER_BOHR_MAGNETON = 9.2740101e-21
ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON = ESU_CM_PER_EBOHR * ERG_PER_GAUSS_PER_BOHR_MAGNETON * 1e40
DIPOLE_STRENGTH_PER_EBOHR2 = ESU_CM_PER_EBOHR ** 2 * 1e40

## Masses

## Electron mass in unified atomic mass units (CODATA 2018), for the mass of an ion
## (formerly molecule_graph.ELECTRON_MASS)
ELECTRON_MASS_IN_U = 5.48579909065e-4

## Spectra

## Gaussian band of an electronic transition: molar absorption coefficient at the maximum
## (L mol-1 cm-1) = f * EPS_FWHM_PER_OSCILLATOR_STRENGTH / FWHM (cm-1), f being the oscillator
## strength. From f = 4.3190e-9 * integral of epsilon over the wavenumber (1000 ln10 me c^2 /
## (pi NA e^2), cgs) and the area of a Gaussian band, epsilon_max * FWHM * sqrt(pi / (4 ln 2)):
## 2.1751272e8 with CODATA 2018 (the same digits with CODATA 2022). Same value from eq. 5 of the
## Gaussian, Inc. technical note (https://gaussian.com/uvvisplot/): 1.3062974e8 f / sigma, sigma
## = FWHM / (2 sqrt(ln 2)) being the half-width at 1/e, gives 2.1751278e8.
## Until 29/11/2026 the value was 2.174e8, taken from GaussSum: 0.05 % too low (probably the area
## factor 1.0645 rounded to 1.065: 1 / (4.319e-9 * 1.065) = 2.1740e8), so every absorption,
## emission and phosphorescence epsilon was 0.05 % too low (tests/test_spectrum_intensity.py).
## Formerly f_to_eps_peak.
EPS_FWHM_PER_OSCILLATOR_STRENGTH = 2.175127e8

## Rotatory strength (cgs, esu^2 cm^2) = R_PER_CD_AREA * integral of Delta-epsilon / wavenumber
## over the CD band: Stephens and Harada, Chirality 2010, 22, 229, eq. 1. Their eq. 1a gives the
## constant, 3 h c 10^3 ln10 / (32 pi^3 NA) = 2.29648e-39 (CODATA after 2003), and keeps
## 2.296e-39, the 2.297e-39 of some articles being outdated. CODATA 2018 and 2022 also give
## 2.29648e-39 (computed on 29/11/2026). Formerly R_to_cd_area.
R_PER_CD_AREA = 2.296e-39
