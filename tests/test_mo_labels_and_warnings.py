"""MO labels beyond the last MO, warnings on the structure (imaginary frequency, ORCA
optimization not converged), spin letter of a state symmetry.

Moved from tests/test_corrections_revue2.py (code review of 19/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged, read_steps of tests/helpers.py replaces the copy of that file (same function).
"""
import contextlib
import io
import os
import unittest

import yaml

from quchemreport.config.config import Config
from quchemreport.data_enrichment import compute, wavefunction
from quchemreport.utility_services.naming import spin_letter
from quchemreport.utility_services.computed_data import init_computed_data
from quchemreport.report_generator.logfiles import quality_warnings
from tests.datafiles import log
from tests.helpers import read_steps

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def config_for(paths_types, solver="gaussian"):
    with open(os.path.join(ROOT, "example.yaml")) as fd:
        cfg = yaml.safe_load(fd)
    cfg["program"] = solver
    cfg["logfiles"] = [dict(path=p, type=t, **({"reference": True} if i == 0 else {}))
                       for i, (p, t) in enumerate(paths_types)]
    return Config(**cfg)


class NamingTest(unittest.TestCase):
    def test_spin_letter(self):
        self.assertEqual(spin_letter("Singlet-B1"), "S")
        self.assertEqual(spin_letter("Singlet"), "S")          # ORCA
        self.assertEqual(spin_letter("Triplet-A1"), "T")
        self.assertEqual(spin_letter("3.002-?Sym"), "")        # unrestricted Gaussian


class MOLabelsTest(unittest.TestCase):
    def test_lumo_plus_one_beyond_the_last_mo(self):
        # He/6-31G: 2 MOs, lumo+1 does not exist (it passed the check and crashed in the grids)
        he = read_steps(log("gaussian/small/He.log"))[0]
        config = config_for([(log("gaussian/small/He.log"), "opt")])
        with contextlib.redirect_stdout(io.StringIO()):
            labels, indexes = wavefunction.compute_MO_labels_and_indexes(he, config, "He.log")
        self.assertEqual(indexes, [[0, 1]])
        self.assertEqual(labels, [["homo", "lumo"]])


class StructureWarningsTest(unittest.TestCase):
    def warnings_for(self, models):
        computed = init_computed_data(len(models))
        with contextlib.redirect_stdout(io.StringIO()):
            compute.extract_simple_data(models, models[0], computed)
        return quality_warnings(computed)

    def test_imaginary_frequency(self):
        warnings = self.warnings_for(read_steps(log("gaussian/small/NH3_plan.log")))
        self.assertEqual(len(warnings), 1)
        self.assertIn("889.8i", warnings[0])

    def test_minimum_has_no_warning(self):
        self.assertEqual(self.warnings_for(read_steps(log("gaussian/h2o/H2O_FREQ.log"))), [])

    def test_orca_optimization_not_converged(self):
        models = read_steps(log("orca6/maxiter/H2O_maxiter.out"), "orca")
        warnings = self.warnings_for(models)
        self.assertTrue(any("did not converge" in w for w in warnings))
