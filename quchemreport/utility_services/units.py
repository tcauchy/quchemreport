## -*- encoding: utf-8 -*-
"""Physical constants and conversion factors: the only place where they are written.

Names (decision of 29/11/2026, review step 3a): a conversion factor is called ``X_PER_Y``, the
number of X in one Y, so that a value in Y is multiplied by it to get X (EV_PER_HARTREE: an
energy in hartree times EV_PER_HARTREE is in eV). The former names ``a_to_b`` were ambiguous
and one was reversed: ``ea0_to_D`` (0.3934) converted Debye to e.bohr, not e.bohr to Debye.
CM1 stands for cm-1 (wavenumber). A physical constant is called ``NAME_IN_UNIT``.

Where the values come from (rule approved by the maintainer on 29/11/2026, review step 3b):
- A value that cclib converted is converted back with cclib's own factors, through
  cclib.parser.utils.convertor, never with a CODATA value: cclib turns the energies of the log
  into eV with 27.21138505 (hartree -> eV), and the excitation energies printed in eV into
  cm-1 through the hartree (eV / 27.21138505 * 219474.6313708, i.e. 8065.544292 cm-1 per eV).
  Converting back with the same factors recovers the numbers of the log exactly; a CODATA value
  would not: on the total energy of acetone (192.9 Eh) the difference is 8e-6 Eh, its fifth
  decimal. The functions of this kind are at the end of this module (*_cclib) and in
  parser_engine.scanlog._hartree.
- Every other factor (our own computations: grids in bohr, MEP in hartree, dipoles in e.bohr,
  energy differences in hartree) comes from one set of constants, CODATA 2022 (the values of
  scipy.constants 1.16.3, read on 29/11/2026; publication reference to be confirmed), with the
  digits written here so that a new version of scipy does not change the reports.
- History: step 3a (29/11/2026) gathered here the constants of ten modules, each with the value
  it had (some in two or three roundings: 8065.543937, 8065.544 and 8065.54 cm-1 per eV; 627.510
  and 627.509 kcal/mol per hartree; three Bohr radii); step 3b (29/11/2026) unified them with the
  rule above. The values before step 3b are given in the comments.
"""

import cclib
import numpy as np

## Lengths

## Angstrom in one bohr (Bohr radius, CODATA 2022): a length in bohr times ANGSTROM_PER_BOHR is
## in Angstrom; a length in Angstrom divided by it is in bohr. Named a0_to_A until 29/11/2026
## (A_to_a0 until 24/11/2026); also scanlog.CstBohr2Ang and molecule_graph.BOHR_TO_ANGSTROM.
## Until step 3b: 0.52917721092 (CODATA 2010). The geometries of cclib are in Angstrom as printed
## by Gaussian and ORCA (not converted by cclib), so the CODATA value applies; each program uses
## its own Bohr radius internally (to be confirmed for Gaussian 09 and ORCA 6.1), a difference of
## the order of 1e-9 on the positions.
ANGSTROM_PER_BOHR = 0.529177210544

## Picometres in one bohr (formerly a0_to_pm, pm_to_a0 until 24/11/2026)
PM_PER_BOHR = ANGSTROM_PER_BOHR*100

## The QMCkl grids used until step 3b the factor of orbkit, the former grid engine
## (BOHR_PER_ANGSTROM_ORBKIT = 1.8897261259693365, a0 derived from the CODATA 2014 e, me, hbar and
## eps0); they now divide by ANGSTROM_PER_BOHR like the rest of the code.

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

## eV in one hartree (CODATA 2022), for the electron affinity and the ionization potential of
## the conceptual DFT indices (orbitals_on_grid), differences of total energies recovered in hartree.
## Formerly Eh_to_eV; until step 3b 27.21138505 (CODATA 2010, also cclib's factor).
EV_PER_HARTREE = 27.211386245981

## kcal/mol in one hartree (CODATA 2022: Eh NA / 4184 J), for the MEP values and thresholds and
## the entropy of the report (hartree/K as cclib gives it: Gaussian's (H - G) / T and ORCA's T S
## / T, in hartree in the log, not converted by cclib). Formerly Eh_to_Kcal_mol; until step 3b
## 627.510, and 627.509 for the thresholds of the MEP extrema (mep_surface.PROMINENCE_MIN,
## EQUIVALENT_TOL).
KCAL_MOL_PER_HARTREE = 627.5094740629

## cm-1 in one eV (CODATA 2022), for energies that cclib did not convert: the states of the ORCA
## spin-orbit reader (parser_engine.orca_soc reads the cm-1 printed by ORCA), shown in eV in the
## Jablonski-Perrin diagram and the spin-orbit tables of the report. Until step 3b: 8065.544 there
## (formerly spectrum_plots.CM_TO_EV), 8065.543937 for the energy axis of the spectra and 8065.54 for
## the intersystem-crossing window of the selection of states, which now use the factors of cclib
## (ev_from_cm1_cclib, cm1_from_ev_cclib). cm-1 in one hartree: not used outside cclib's
## conversions (units.Eh_to_cm_1 and scanlog.CstHartree2cm1, unused, removed in step 3a;
## compute.CM_TO_HARTREE, 1 / 219474.6313705, replaced by hartree_from_cm1_cclib).
CM1_PER_EV = 8065.543937349
EV_PER_CM1 = 1.0 / CM1_PER_EV

## Dipoles

## e.bohr in one Debye (CODATA 2022; 1 D = 1e-21 / c C m exactly): a dipole in e.bohr divided by
## EBOHR_PER_DEBYE is in Debye. Formerly ea0_to_D, a reversed name (orbitals_on_grid divided by it,
## scene_3d took its inverse); until step 3b 0.393430307. The unused eA_to_D (0.2081943, also
## reversed: e.A in one Debye) was removed (29/11/2026).
EBOHR_PER_DEBYE = 0.3934302697863
## Debye in one e.bohr, for the length of the transition dipole arrows (formerly
## scene_3d.EBOHR_TO_DEBYE)
DEBYE_PER_EBOHR = 1.0 / EBOHR_PER_DEBYE

## Rotatory and dipole strengths (cgs, as printed by Gaussian and ORCA: 10^-40 erg.esu.cm/G and
## 10^-40 esu^2 cm^2): 1 e.bohr = 2.5417464715e-18 esu.cm (1 D = 1e-18 esu.cm exactly) and
## 1 Bohr magneton = 9.2740100657e-21 erg/G (CODATA 2022), so that a transition dipole of 1 e.bohr
## parallel to a magnetic one of 1 Bohr magneton gives R = 235.72 (the factor of Gaussian's
## "R(length) = -235.7 mu.m"), and D = |mu|^2 = 1 (e.bohr)^2 gives 64604.7. Formerly
## compute.EBOHR_CGS, BOHR_MAGNETON_CGS, ROTATORY_UNIT and DIPOLE_STRENGTH_UNIT; until step 3b
## 2.541746e-18 (another rounding of the same quantity as 1e-18 / EBOHR_PER_DEBYE) and
## 9.2740101e-21.
ESU_CM_PER_EBOHR = 1e-18 * DEBYE_PER_EBOHR
ERG_PER_GAUSS_PER_BOHR_MAGNETON = 9.2740100657e-21
ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON = ESU_CM_PER_EBOHR * ERG_PER_GAUSS_PER_BOHR_MAGNETON * 1e40
DIPOLE_STRENGTH_PER_EBOHR2 = ESU_CM_PER_EBOHR ** 2 * 1e40

## Thermochemistry

## Boltzmann constant in hartree per kelvin, and the pascal in one atmosphere, for the change of
## standard state of the free energy from the ideal gas at the pressure of the log to 1 mol/L
## (data_enrichment.thermochemistry, audit finding F-SCI-5, 18/12/2026): k = 1.380649e-23 J/K and
## e = 1.602176634e-19 C are exact (SI 2019), the hartree is EV_PER_HARTREE eV; 1 atm = 101325 Pa
## exactly. The gas constant per mole is k N_A, with N_A = 6.02214076e23 mol-1 exact.
BOLTZMANN_HARTREE_PER_K = 1.380649e-23 / (EV_PER_HARTREE * 1.602176634e-19)
BOLTZMANN_J_PER_K = 1.380649e-23
AVOGADRO_PER_MOL = 6.02214076e23
PA_PER_ATM = 101325.0
## mol/m3 in 1 mol/L
MOL_M3_PER_MOL_L = 1000.0
## Planck constant (J s, exact, SI 2019), for the vibrational energies and entropies recomputed with the
## frequencies scaled by the user (data_enrichment.thermochemistry.scaled_thermochemistry)
PLANCK_J_S = 6.62607015e-34
HARTREE_J = EV_PER_HARTREE * 1.602176634e-19

## Masses

## Electron mass in unified atomic mass units (CODATA 2022), for the mass of an ion
## (formerly molecule_graph.ELECTRON_MASS; until step 3b 5.48579909065e-4, CODATA 2018)
ELECTRON_MASS_IN_U = 5.485799090441e-4
## Atomic mass constant (kg, CODATA 2022) and the angstrom in metres (exact), for the moments of inertia of the
## quasi-RRHO entropy of ORCA (data_enrichment.thermochemistry.mean_moment_of_inertia)
KG_PER_U = 1.66053906892e-27
M_PER_ANGSTROM = 1e-10

## Radiative rates

## Radiative rate of a transition from its oscillator strength (s-1, per unit of f and per cm-2):
## k_r = RADIATIVE_RATE_PER_F_CM1_SQUARED * f * nu^2, nu in cm-1, refractive index 1 (the
## Strickler-Berg relation for a narrow band, Strickler and Berg, J. Chem. Phys. 1962, 37, 814,
## doi:10.1063/1.1733166, eq. 1, which carries a factor n^2 not applied here; Einstein A coefficient). The factor is
## 8 pi^2 e^2 / (me c) in cgs, computed from CODATA 2022 (e and c exact, me = 9.1093837139e-28 g):
## 0.6670252, i.e. 1 / 1.4991938. Until 29/11/2026 the code divided by 1.499 (compute.STRICKLER_BERG,
## a rounding of 1.4992): the rates and lifetimes of the phosphorescence were 1.3e-4 too high and
## too short.
ELEMENTARY_CHARGE_IN_ESU = 1.602176634e-19 * 2.99792458e9   # exact: e (C) times 10 c (cm/s)
ELECTRON_MASS_IN_G = 9.1093837139e-28
SPEED_OF_LIGHT_IN_CM_PER_S = 2.99792458e10                  # exact
RADIATIVE_RATE_PER_F_CM1_SQUARED = (8 * np.pi ** 2 * ELEMENTARY_CHARGE_IN_ESU ** 2
                                    / (ELECTRON_MASS_IN_G * SPEED_OF_LIGHT_IN_CM_PER_S))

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


## Conversions back through cclib's factors (rule at the top of this module)

def hartree_from_cm1_cclib(x):
    """Excitation energies of cclib (cm-1) in hartree, as printed in the log (cclib's factor
    219474.6313708). Used by the velocity-gauge rotatory strengths (data_enrichment.excited_states);
    until step 3b divided by 219474.6313705. Also adds the excitation energy to the SCF energy of
    an optimized excited state (data_enrichment.optimized_excited_states.compute_optimized_state_energies,
    review finding 1.2)."""
    return cclib.parser.utils.convertor(x, "wavenumber", "hartree")


def ev_from_cm1_cclib(x):
    """Excitation energies of cclib (cm-1) in eV, as printed in the log: Gaussian and ORCA print
    them in eV, which cclib converts through the hartree. For the energy axis of the spectra
    (spectrum_plots.UNITS); until step 3b multiplied by 1 / 8065.543937 (4.4e-8 apart)."""
    return cclib.parser.utils.convertor(cclib.parser.utils.convertor(x, "wavenumber", "hartree"),
                                        "hartree", "eV")


def cm1_from_ev_cclib(x):
    """eV in the cm-1 of cclib's excitation energies (inverse of ev_from_cm1_cclib): for a window
    in eV compared with them (state_selection, intersystem crossing; until step 3b 8065.54) and
    the energy axis of the spectra."""
    return cclib.parser.utils.convertor(cclib.parser.utils.convertor(x, "eV", "hartree"),
                                        "hartree", "wavenumber")
