"""An excited_state_number that is not among the states of its log (review step 11.3, Thomas
Cauchy's decision of 06/12/2026: one warning, the report goes on without the emission part).

Real logs of formaldehyde, Gaussian 09: ground-state optimization and T1 optimization
(td=(triplets,nstates=5,root=1): five triplets). Until then the problem was printed in five
places, three of them as "Incoherent excited state optimization detected. Problem with root
number", after the grid computations; conformity.check_emitting_states now says it once,
before them.
"""
import contextlib
import io
import tempfile

import yaml

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from tests.helpers import report_config


def parsed(excited_state_number):
    """(Config, models) of OPT + OPT_ET1, read as a report reads them."""
    cfg = report_config([{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True},
                         {"path": "gaussian/h2co/OPT_ET1.log", "type": ["opt_es"],
                          "excited_state_number": excited_state_number}])
    config = Config(**yaml.safe_load(yaml.safe_dump(cfg)))
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        return config, process_logfile_list(config, log_storage_path=tmp)[1]


def check(capsys, excited_state_number):
    config, models = parsed(excited_state_number)
    capsys.readouterr()
    conformity.check_emitting_states(models, config)
    return capsys.readouterr().err


def test_state_beyond_the_log_warns_once_with_the_entry(capsys):
    err = check(capsys, 7)
    assert err.count("Warning:") == 1
    assert ("Warning: logfiles entry 2 (" in err and "OPT_ET1.log): excited_state_number 7, but this "
            "log has 5 excited states: no emission spectrum" in err)
    assert "Incoherent" not in err


def test_state_of_the_log_gives_no_message(capsys):
    assert check(capsys, 1) == ""
    assert check(capsys, 5) == ""
