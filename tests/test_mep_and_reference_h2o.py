"""H2O series: the reference is found after the single points, the MEP grid equals the direct
sum, and a reference without MO coefficients gives no grid.

Moved from tests/test_corrections_revue.py (code review of 20/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
import contextlib
import io
import os
import tempfile
import unittest
from unittest import mock

import numpy as np
import yaml

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
import quchemreport.quality_check_engine.conformity as conformity
from quchemreport.data_enrichment import compute, electrostatic_potential, qmckl_backend, wavefunction
from quchemreport.utility_services.computed_data import init_computed_data
from tests.datafiles import log

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def parse(files):
    """files: list of (file name, type[, reference]) -> (config, models, validated data)."""
    with open(os.path.join(ROOT, "example.yaml")) as fd:
        cfg = yaml.safe_load(fd)
    cfg["logfiles"] = [dict(path=log("gaussian/h2o/" + f), type=t, **({"reference": True} if ref else {}))
                       for f, t, ref in files]
    config = Config(**cfg)
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        _, models = process_logfile_list(config, log_storage_path=tmp)
        validated = conformity.tests(models, config)
    return config, models, validated


class ReferenceAndMEPTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # SP listed before the reference (formerly IndexError) and anion first (formerly ignored)
        cls.config, cls.models, cls.validated = parse([
            ("H2O_SPminus.log", "sp", False), ("H2O_SPplus.log", "sp", False), ("H2O_OPT.log", "opt", True)])
        cls.ani, cls.cat, cls.opt = cls.models

    def test_reference_after_single_points(self):
        self.assertEqual(self.validated.ref_log_file_idx, 2)
        self.assertIs(self.validated.data_for_discretization, self.opt)

    def test_mep_matches_direct_sum(self):
        step = 0.4
        # At this coarse step every core is badly sampled: check the convolution alone,
        # without the core spheres (tested in test_real_calculations.test_mep_core_spheres).
        with contextlib.redirect_stdout(io.StringIO()), \
                mock.patch.object(electrostatic_potential, "CORE_CHARGE_TOLERANCE", np.inf):
            rho, mep, X, Y, Z, raw = electrostatic_potential.MEP_on_grid(self.opt, grid_step=step, nproc=2)
        geo = qmckl_backend.Wavefunction(self.opt).geometry
        charges = np.array(self.opt.molecule.atoms_Z, float)
        points = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
        r, d3r = rho.ravel(), step**3
        for k in np.random.default_rng(1).choice(len(points), 50, replace=False):
            d = np.linalg.norm(points - points[k], axis=1)
            d[k] = np.inf
            dn = np.linalg.norm(geo - points[k], axis=1)
            dn[dn < 5e-4] = np.inf
            direct = np.sum(charges / dn) - d3r * (r[k] + np.sum(r / d))
            self.assertAlmostEqual(mep.ravel()[k], direct, places=10)
        # raw density returned for the Fukui functions, renormalized one for the MEP
        self.assertAlmostEqual(rho.sum() * d3r, 10.0, places=8)
        self.assertFalse(np.allclose(raw, rho))

    def test_reference_without_mo_coefficients(self):
        _, models, validated = parse([("H2O_OPT_NOpop.log", "opt", True)])
        self.assertIsNone(validated.data_for_discretization)
        cd = init_computed_data(1)
        compute.extract_simple_data(models, models[validated.ref_log_file_idx], cd)
        with contextlib.redirect_stdout(io.StringIO()):
            wavefunction.compute_MO_diagrams(cd, None, 2, 0.3)
            self.assertIsNone(wavefunction.compute_MEP_maps(cd, None, 2, 0.3))
