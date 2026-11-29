"""Physical constants are written only in utility_services/units.py (review step 3a, 29/11/2026).

Before step 3a the same constant was written in up to five modules with different roundings
(eV <-> cm-1: 8065.543937, 8065.544 and 8065.54; kcal/mol: 627.510 and 627.509), so that a
correction in one place left the others behind. This test reads the numbers of the code (not
of the comments or docstrings) of every module and fails when one of them is a known constant.
"""

import io
import math
import tokenize
from pathlib import Path

import cclib

from quchemreport.utility_services import units

PACKAGE = Path(__file__).resolve().parent.parent / "quchemreport"

# Constants that belong to units.py, by value (any rounding to 4 significant digits or more is
# caught: relative tolerance 1e-3). 1e7 is exact, so it is matched exactly.
CONSTANTS = {
    "bohr in Angstrom": 0.529177,
    "Angstrom in bohr": 1.889726,
    "eV in hartree": 27.2114,
    "cm-1 in hartree": 219474.63,
    "kcal/mol in hartree": 627.5095,
    "cm-1 in eV": 8065.544,
    "e.bohr in Debye": 0.393430,
    "Debye in e.bohr": 2.541746,
    "e.bohr in esu.cm": 2.541746e-18,
    "Bohr magneton in erg/G": 9.274010e-21,
    "electron mass in u": 5.485799e-4,
    "epsilon * FWHM per f": 2.1751e8,
    "R per CD area": 2.296e-39,
}


def code_numbers(path):
    """(line, value) of the number literals of a module, outside comments and strings."""
    with open(path, encoding="utf-8") as f:
        tokens = tokenize.generate_tokens(io.StringIO(f.read()).readline)
        for tok in tokens:
            if tok.type == tokenize.NUMBER:
                try:
                    yield tok.start[0], float(tok.string.replace("_", ""))
                except ValueError:  # complex or other literals
                    continue


def test_constants_only_in_units():
    found = []
    for path in sorted(PACKAGE.rglob("*.py")):
        if path.name == "units.py":
            continue
        for line, value in code_numbers(path):
            if value == 1e7:
                found.append(f"{path.relative_to(PACKAGE)}:{line}: 1e7 (units.NM_PER_CM)")
                continue
            for name, constant in CONSTANTS.items():
                if value != 0 and math.isclose(value, constant, rel_tol=1e-3):
                    found.append(f"{path.relative_to(PACKAGE)}:{line}: {value!r} ({name})")
    assert not found, "constants outside utility_services/units.py:\n" + "\n".join(found)


def test_cclib_convertor_is_the_former_division():
    """scanlog._hartree uses cclib's convertor instead of its own copy of cclib's factor
    (27.21138505): the same division, so the energies are unchanged to the bit."""
    for value in (-192.89516 * 27.21138505, -5248.123456789, 0.1, 1e-7):
        assert cclib.parser.utils.convertor(value, "eV", "hartree") == value / 27.21138505


def test_derived_factors():
    """The inverse and derived factors are computed from the base ones, not written twice."""
    assert units.PM_PER_BOHR == units.ANGSTROM_PER_BOHR * 100
    assert units.EV_PER_CM1 == 1.0 / units.CM1_PER_EV
    assert units.HARTREE_PER_CM1 == 1.0 / units.CM1_PER_HARTREE
    assert units.DEBYE_PER_EBOHR == 1.0 / units.EBOHR_PER_DEBYE
    assert abs(units.ROTATORY_STRENGTH_PER_EBOHR_BOHR_MAGNETON - 235.72) < 0.01
    assert abs(units.DIPOLE_STRENGTH_PER_EBOHR2 - 64604.7) < 0.1
