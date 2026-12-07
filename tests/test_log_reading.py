"""Reading of the logs: a log that cclib cannot read, thermochemistry, ROHF is not closed shell,
functional of ORCA, solvent and CM5 / Hirshfeld charges, bonds of the last geometry of a
Gaussian optimization, orbitals of an optimized excited state.

Moved from tests/test_corrections_revue.py, test_corrections_revue2.py (code reviews of 20/11 and 19/11/2026) and test_report_review_27.py (27/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged, the helper read_steps of tests/helpers.py replaces the copy of test_corrections_revue2.py (same function).
"""
import contextlib
import io
import os
import tempfile
import unittest

import yaml

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
import quchemreport.quality_check_engine.conformity as conformity
from quchemreport.parser_engine.scanlog import _orca_functional
from quchemreport.data_enrichment import excited_states
from tests.helpers import read_steps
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


class ReadingTest(unittest.TestCase):

    def test_unreadable_log_gives_clear_error(self):
        from quchemreport.parser_engine.scanlog import ScanlogException
        with self.assertRaises(ScanlogException) as ctx:
            parse([("H2O_OPT_ES.log", "opt", True)])
        self.assertIn("H2O_OPT_ES.log", str(ctx.exception))

    def test_zero_point_and_thermal_energies(self):
        _, models, _ = parse([("H2O_FREQ.log", "freq", True)])
        freq = models[0].results.freq
        self.assertAlmostEqual(freq.zero_point_energy, 0.021167)
        self.assertAlmostEqual(freq.electronic_thermal_energy, -76.384952)


class OpenShellTest(unittest.TestCase):
    def test_rohf_is_not_closed_shell(self):
        rohf = read_steps(log("gaussian/small/O2_ROHF.log"))[0]
        self.assertEqual(str(rohf.comp_details.general.is_closed_shell), "False")
        h2o = read_steps(log("gaussian/h2o/H2O_OPT.log"))[0]
        self.assertEqual(str(h2o.comp_details.general.is_closed_shell), "True")


class OrcaFunctionalTest(unittest.TestCase):
    def test_functional_definition(self):
        b3lyp = _orca_functional(log("orca6/maxiter/H2O_maxiter.out"), ["B3LYP", "def2-SVP", "Opt"])
        self.assertEqual(b3lyp, "B3LYP (Exchange B88, Correlation LYP, HF exchange 0.2, DF-GGA-X 0.72, DF-GGA-C 0.81)")
        self.assertIsNone(_orca_functional(log("gaussian/h2o/H2O_OPT.log")))

    def test_parsed_model(self):
        model = read_steps(log("orca5/h2o_td/TD.out"), "orca")[0]
        self.assertTrue(model.comp_details.general.functional.startswith("PBE0 (Exchange PBE, Correlation PBE"))


class EmissionOrbitalsTest(unittest.TestCase):
    def test_opt_es_log_has_its_orbitals(self):
        es = read_steps(log("gaussian/h2co/OPT_ES1.log"))[0]
        self.assertTrue(excited_states._has_orbitals(es))


def test_gas_phase_and_solvent_descriptions():
    from quchemreport.parser_engine.scanlog import solvent_description
    assert solvent_description({}) == ("none (gas phase)", None)
    text, model = solvent_description({"solvent_model": "SMD-IEFPCM", "solvent_name": "water",
                                       "solvent_params": {"epsilon": 78.3553}})
    assert model == "SMD-IEFPCM"
    assert text == "water (SMD-IEFPCM, dielectric constant 78.36)"
    m = read_steps("gaussian/h2co/OPT.log")[-1]
    assert m.comp_details.general.solvent == "none (gas phase)"


def test_gaussian_smd_solvent_and_cm5_charges():
    m = read_steps("gaussian/solvent/SP_SMD.log")[-1]
    general = m.comp_details.general
    assert general.solvent.startswith("water (SMD-IEFPCM, dielectric constant 78.3")
    assert general.solvent_reaction_field == "SMD-IEFPCM"
    w = m.results.wavefunction
    assert len(w.Hirshfeld_partial_charges) == 3 and len(w.CM5_partial_charges) == 3
    assert abs(sum(w.CM5_partial_charges)) < 1e-3
    assert w.CM5_partial_charges[0] < w.Hirshfeld_partial_charges[0] < 0     # CM5 more polar on O


def test_orca_cpcm_solvent_and_hirshfeld_charges():
    m = read_steps("orca6/solvent/SP_CPCM.out", "orca")[-1]
    assert m.comp_details.general.solvent_reaction_field.startswith("CPCM")
    assert "water" in m.comp_details.general.solvent or "unnamed" in m.comp_details.general.solvent
    assert len(m.results.wavefunction.Hirshfeld_partial_charges) == 3
    assert m.results.wavefunction.CM5_partial_charges is None      # not computed by ORCA


def test_gaussian_optimization_bonds_of_the_last_geometry():
    """A Gaussian optimization is read and its bonds are those of the last geometry. Until
    28/11/2026 the bonds came from an XYZ block, built by QuChemReport because the XYZ writer of
    cclib master after 1.8.1 raised IndexError for every Gaussian optimization (27/11/2026);
    RDKit now takes the atoms and coordinates directly."""
    from tests.helpers import read_steps
    m = read_steps("gaussian/h2co/OPT.log")[-1]
    assert m.molecule.atoms_Z == [6, 8, 1, 1]
    assert m.molecule.connectivity.atom_pairs == [(0, 1), (0, 2), (0, 3), (1, 0), (2, 0), (3, 0)]
    assert m.molecule.formula == "CH2O"
