"""Conformity checks: basis sets that can be put on a grid, a different formula stops with
ConformityError, nuclear repulsion energies and geometries compared whatever the orientation.

Moved from tests/test_corrections_revue2.py (code review of 19/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged, read_steps of tests/helpers.py replaces the copy of that file (same function).
"""
import contextlib
import io
import unittest
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation

from quchemreport.utility_services import geometry as geometry_tools
from quchemreport.parser_engine.scanlog import nuclear_repulsion_energy
import quchemreport.quality_check_engine.conformity as conformity
from tests.datafiles import geometry, log
from tests.helpers import read_steps


class BasisTest(unittest.TestCase):
    def reference(self, ao_names, package="gaussian"):
        return conformity.ReferenceData(charge_ref=0, multiplicity_ref=1, MO_coeff_ref=[[[1.0]]],
                                        basis_sets_ref="basis", ao_names_ref=ao_names,
                                        package_ref=package, data_for_discretization=None)

    def test_s_functions_only(self):
        with contextlib.redirect_stdout(io.StringIO()):
            discret, _ = conformity.check_basis_and_MO_coefficients(self.reference(["He1_1S", "He1_2S"]))
        self.assertTrue(discret)

    def test_s_and_p_still_cartesian(self):
        with contextlib.redirect_stdout(io.StringIO()):
            discret, _ = conformity.check_basis_and_MO_coefficients(self.reference(["H1_1S", "H1_2PX", "H1_2PY"]))
        self.assertTrue(discret)


class ConformityExitTest(unittest.TestCase):
    def test_raises_conformity_error(self):
        # sys.exit(1) until 06/12/2026 (review step 11): cli.py now turns the error into status 1
        models = [SimpleNamespace(metadata=SimpleNamespace(log_file=name)) for name in ("a.log", "b.log")]
        data = SimpleNamespace(nb_files=2, formulas_nocharges=["H2O", "NH3"], list_data_models=models)
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(conformity.ConformityError):
            conformity.check_formula(data)


class NuclearRepulsionTest(unittest.TestCase):
    def test_orientation_and_small_change(self):
        Z, x = geometry("phenanthrene")

        def nre(coords):
            return nuclear_repulsion_energy(SimpleNamespace(natom=len(Z), atomnos=Z, atomcoords=np.array([coords])))

        ref = nre(x)
        for seed in range(50):   # same geometry, other orientations (printed with 6 decimals)
            y = np.round(Rotation.random(random_state=seed).apply(x - x.mean(0)), 6)
            self.assertTrue(conformity.same_nre(ref, nre(y)))
        z = x.copy()             # one bond 0.001 A longer: another geometry
        z[0] += (z[0] - z[1]) / np.linalg.norm(z[0] - z[1]) * 0.001
        self.assertFalse(conformity.same_nre(ref, nre(z)))

    def test_same_geometry_needs_same_orientation(self):
        a = read_steps(log("gaussian/h2co/OPT.log"))[0]
        b = read_steps(log("gaussian/h2co/TD.log"))[0]          # same geometry (geom=check)
        es = read_steps(log("gaussian/h2co/OPT_ES1.log"))[0]
        self.assertTrue(geometry_tools.same_geometry(a, b))
        self.assertFalse(geometry_tools.same_geometry(a, es))
