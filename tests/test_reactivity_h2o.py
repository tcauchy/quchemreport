"""Conceptual DFT and Fukui functions on the H2O series (OPT, cation and anion single points):
global indices in eV, condensed f+, single points found whatever their place in the YAML file,
Fukui functions with the cation only.

Moved from tests/test_corrections_revue.py (code review of 20/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
import contextlib
import io
import os
import tempfile
import unittest

import numpy as np
import yaml

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
import quchemreport.quality_check_engine.conformity as conformity
from quchemreport.data_enrichment import compute, compute_flags, conceptual_dft, reactivity
from quchemreport.utility_services.parameters import DEFAULT_NPROC
from quchemreport.utility_services import units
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


class ReactivityTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # SP listed before the reference (formerly IndexError) and anion first (formerly ignored)
        cls.config, cls.models, cls.validated = parse([
            ("H2O_SPminus.log", "sp", False), ("H2O_SPplus.log", "sp", False), ("H2O_OPT.log", "opt", True)])
        cls.ani, cls.cat, cls.opt = cls.models

    def test_cdft_in_eV_and_mulliken_fplus(self):
        E = lambda m: m.results.wavefunction.total_molecular_energy
        r = conceptual_dft.CDFT_indices(self.opt, self.ani, self.cat)
        self.assertAlmostEqual(r.A, (E(self.opt) - E(self.ani)) * units.EV_PER_HARTREE, places=8)
        self.assertAlmostEqual(r.I, (E(self.cat) - E(self.opt)) * units.EV_PER_HARTREE, places=8)
        q = lambda m: np.array(m.results.wavefunction.Mulliken_partial_charges)
        np.testing.assert_allclose(r.fplus_mulliken, q(self.opt) - q(self.ani))

    def test_sp_found_at_index_zero(self):
        cd = init_computed_data(3)
        compute.extract_simple_data(self.models, self.opt, cd)
        flags = compute_flags.ComputeFlags(**{k: False for k in compute_flags.ComputeFlags.__dataclass_fields__})
        flags.compute_CDFT_global_indices = True
        with contextlib.redirect_stdout(io.StringIO()):
            reactivity.compute_reactivity(cd, self.validated, self.opt, self.models, flags, 0.3, nproc=DEFAULT_NPROC)
        self.assertIsNotNone(cd.results.wavefunction.A)
        self.assertIsNotNone(cd.results.wavefunction.I)

    def test_fukui_cation_only_and_invalid_precomputed_density(self):
        cd = init_computed_data(3)
        with contextlib.redirect_stdout(io.StringIO()):
            reactivity.compute_fukui_functions(cd, self.opt, None, self.cat, 0.3, nproc=DEFAULT_NPROC)
            f_plus, *_ = conceptual_dft.fukui_function(self.opt, self.ani, precomputed_rho_opt=False, grid_step=0.3, nproc=2)
        f_minus = cd.derived.reactivity.fukui_functions.f_minus.voxels
        self.assertAlmostEqual(f_minus.sum() * 0.3**3, 1.0, delta=0.02)
        self.assertAlmostEqual(f_plus.sum() * 0.3**3, 1.0, delta=0.02)
