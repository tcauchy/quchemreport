"""Numeric locale of the process once Mayavi has started Qt (visu_mayavi, 30/11/2026).

Importing mlab sets LC_NUMERIC to the user's locale (fr_FR on the lab machines): the C and C++
libraries then write "0,757200" and read "0.7572" as 0. visu_mayavi puts it back to C. Each
check runs in a subprocess: the locale belongs to the whole process, and the pytest process
has already imported Mayavi. The run is imported as cli.py does (execution_engine.engine): the
order matters, as loading Tcl also puts the locale back to C (cclib imports openbabel.pybel,
which imports tkinter): with visu_mayavi imported alone, Tcl came after Qt and hid the problem.
"""
import os
import subprocess
import sys

import pytest

from tests.helpers import ROOT

PROBE = """
import ctypes, locale
{imports}
libc = ctypes.CDLL(None)
libc.snprintf.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_char_p, ctypes.c_double]
buf = ctypes.create_string_buffer(32)
libc.snprintf(buf, 32, b"%f", 0.7572)
from rdkit import Chem
z = Chem.MolFromXYZBlock("2\\n\\nH 0 0 0\\nH 0 0 0.7572\\n").GetConformer().GetAtomPosition(1).z
print(locale.setlocale(locale.LC_NUMERIC), buf.value.decode(), z)
"""


def probe(imports):
    """LC_NUMERIC, a number written by C printf and a z coordinate read by RDKit, in a French
    session after the given imports."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("LC_")}
    env.update(LANG="fr_FR.UTF-8", PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    out = subprocess.run([sys.executable, "-W", "ignore", "-c", PROBE.format(imports=imports)], env=env, cwd=ROOT,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    return out.strip().splitlines()[-1].split()


def test_visu_mayavi_puts_the_numeric_locale_back_to_c():
    before = probe("from mayavi import mlab")
    if before[0] == "C":
        pytest.skip("fr_FR.UTF-8 not installed, or Qt no longer sets the numeric locale")
    # what visu_mayavi protects the run from: the French locale of Qt
    assert before[1:] == ["0,757200", "0.0"]
    assert probe("import quchemreport.execution_engine.engine") == ["C", "0.757200", "0.7572"]
