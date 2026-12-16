"""Formula check with ions of charge 3 or more (known error OB1, fixed 15/12/2026).

The formulas end with one charge sign per unit (molecule_graph.formula: H2O+++); before the fix,
conformity.extract_data_models removed as many signs as the charge has characters in digits, right
for |charge| <= 2 only, so a set mixing an ion of charge 3 or more with another charge stopped on
"not all of the same molecule". Real logs: Gaussian 09 D.01 single points of H2O at charges +3 and
-3 (doublets), B3LYP/6-31G* as H2O_SPplus.log, at the last geometry of H2O_OPT.log
(studies/2026-12-06-audits/ob1/calcs, job 63393).

Run (see tests/README.md): tests/run_tests.sh -k formula_charge
"""
import contextlib
import io
import tempfile

import pytest
import yaml

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from quchemreport.utility_services.molecule_graph import formula
from tests.helpers import report_config

OPT = "gaussian/h2o/H2O_OPT.log"


def extracted(*sp_paths):
    """ExtractedData of H2O_OPT.log (reference, opt) and single points (sp), read as a report reads them."""
    entries = [{"path": OPT, "type": ["opt"], "reference": True}] + [{"path": p, "type": ["sp"]} for p in sp_paths]
    cfg = report_config(entries, "gaussian")
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        models = process_logfile_list(Config(**yaml.safe_load(yaml.safe_dump(cfg))), log_storage_path=tmp)[1]
    return conformity.extract_data_models(models)


@pytest.mark.parametrize("ion, charge, written", [("gaussian/h2o/H2O_SP3plus.log", 3, "H2O+++"),
                                                  ("gaussian/h2o/H2O_SP3minus.log", -3, "H2O---")])
def test_ion_of_charge_three_has_the_formula_of_the_molecule(ion, charge, written):
    data = extracted(ion)
    assert data.charges == [0, charge] and data.formulas == ["H2O", written]
    assert data.formulas_nocharges == ["H2O", "H2O"]          # before the fix: ["H2O", "H2O+"] / ["H2O", "H2O-"]
    with contextlib.redirect_stdout(io.StringIO()):
        conformity.check_formula(data)                        # before the fix: ConformityError


def test_every_charge_from_minus_five_to_plus_five():
    water = [1, 8, 1]
    for charge in range(-5, 6):
        written = formula(water, charge)
        assert len(written) == len("H2O") + abs(charge)              # one sign per unit
        assert conformity.formula_without_charge(written) == "H2O"
    assert conformity.formula_without_charge("C4H7NO+++") == "C4H7NO"    # the example of known_errors.md
