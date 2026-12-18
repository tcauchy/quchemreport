"""Conventions of the thermochemistry of each frequency calculation (audit finding F-SCI-5, 18/12/2026).

Why: the free energy and the entropy given by Gaussian and ORCA hold only with their conventions, which the
report did not state: the ideal gas at the temperature and pressure of the log (1 atm by default), the
rotational symmetry number of the point group the program found, unscaled frequencies, and the model of the
vibrational entropy, which is not the same in the two programs. Measured on the 26 frequency logs of
tests/data (studies, validation/fsci5_20261218/FINDINGS.md): ORCA 6.1 and 7.0 compute the vibrational
entropy with the quasi-RRHO of Grimme (Chem. Eur. J. 2012, 18, 9955; reference frequency 100 cm-1) by
default, Gaussian 09 with the harmonic oscillator. The same molecule thus gets another S and G from the two
programs when it has modes below about 100 cm-1 (acetone, methyl torsion at 24 cm-1).

The values of the log are not changed here: this module only describes them, and gives for a log in an
implicit solvent the change of standard state of G from the gas at the pressure of the log to a solution
at 1 mol/L, RT ln(c R T / P) (1.89 kcal/mol at 298.15 K and 1 atm), which neither program adds.
"""

import math
from typing import Optional

from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.log_data import GAS_PHASE
from quchemreport.utility_services.units import (AVOGADRO_PER_MOL, BOLTZMANN_HARTREE_PER_K, BOLTZMANN_J_PER_K,
                                                 MOL_M3_PER_MOL_L, PA_PER_ATM)


def vibrational_entropy_model(package: Optional[str], named_model: Optional[str]) -> Optional[str]:
    """Model of the vibrational entropy of one log.

    Parameters
    ----------
    package : str or None
        cclib package name ("Gaussian", "ORCA").
    named_model : str or None
        The model as the program names it (cclib metadata vibrational_entropy_model): "QRRHO" for ORCA 5
        and later.

    Returns
    -------
    str or None
        "QRRHO", "harmonic" for Gaussian, which does not name its model: its thermochemistry is the
        rigid rotor and harmonic oscillator of every mode (J. W. Ochterski, Thermochemistry in Gaussian,
        Gaussian, Inc., 2000); None for another program, or for ORCA without the model line (before
        ORCA 5, not tested).
    """
    if named_model:
        return named_model
    if (package or "").lower() == "gaussian":
        return "harmonic"
    return None


def solution_standard_state_correction(temperature: Optional[float], pressure: Optional[float]) -> Optional[float]:
    """Free energy change (hartree) from the ideal gas at the pressure of the log to 1 mol/L.

    G(1 mol/L) - G(gas, P) = k T ln(c R T / P), with c = 1 mol/L: the molar volume of the gas over that of
    the solution (the usual correction, e.g. 1.89 kcal/mol at 298.15 K and 1 atm). Gaussian and ORCA
    give G of the gas at P even in an implicit solvent: the solvation energy of the SCF is in the
    electronic energy, the translational entropy is that of the gas.

    Returns
    -------
    float or None
        None without temperature or pressure.
    """
    if not temperature or not pressure:
        return None
    gas_mol_per_m3 = pressure * PA_PER_ATM / (BOLTZMANN_J_PER_K * AVOGADRO_PER_MOL * temperature)
    return BOLTZMANN_HARTREE_PER_K * temperature * math.log(MOL_M3_PER_MOL_L / gas_mol_per_m3)


def compute_thermochemistry_conventions(computed_data: ComputedData) -> None:
    """Fill ``derived.thermochemistry`` for every log with a temperature (a frequency calculation)."""
    freq = computed_data.comp_details.freq
    derived = computed_data.derived.thermochemistry
    package = computed_data.comp_details.general.package
    for i, temperature in enumerate(freq.temperature):
        if temperature is None:
            continue
        derived.vibrational_entropy_model[i] = vibrational_entropy_model(package, freq.vibrational_entropy_model[i])
        solvent = computed_data.comp_details.general.solvent[i]
        # implicit solvent read (not the gas phase, not a model asked in the input and not read)
        if solvent and solvent != GAS_PHASE and not solvent.startswith("unknown"):
            derived.solution_standard_state_correction[i] = solution_standard_state_correction(
                temperature, freq.pressure[i])
