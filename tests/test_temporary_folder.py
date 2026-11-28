"""engine.run removes its temporary folder (the log files split into steps).

Finding 1.7 of the review of 28/11/2026 (validation/revue_complete_20261128/JOURNAL.md):
tempfile.mkdtemp was never removed; 574 folders (2.0 GB) had piled up in /tmp on the login
node. The stages after the parsing are replaced by stubs: only the folder is tested here, the
full runs being covered by the slow and snapshot tests.
"""
import os
import tempfile

import pytest

import quchemreport.execution_engine.engine as engine
from quchemreport.config.config import Config
from tests.helpers import report_config


@pytest.fixture
def run(tmp_path, monkeypatch):
    """engine.run on the H2CO OPT log, with the temporary folders created in tmp_path/tmp."""
    # the log is uncompressed (tests.datafiles) before /tmp is redirected
    cfg = report_config([{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True}])
    tmp = tmp_path / "tmp"
    tmp.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(tmp))
    cfg["output"]["output_path"] = str(tmp_path / "out")
    config = Config(**cfg)
    monkeypatch.setattr(engine, "generate_visualization", lambda *a, **k: None)
    monkeypatch.setattr(engine, "generate_report", lambda *a, **k: None)
    return config, tmp


def test_temporary_folder_removed_after_a_report(run, monkeypatch):
    config, tmp = run
    seen = []
    real = engine.compute_data

    def compute(*args, **kwargs):
        seen.extend(os.listdir(tmp))          # the step files exist while the report runs
        return real(*args, **kwargs)
    monkeypatch.setattr(engine, "compute_data", compute)
    engine.run(config)
    assert seen, "no temporary folder was used"
    assert os.listdir(tmp) == []


def test_temporary_folder_removed_after_an_error(run, monkeypatch):
    config, tmp = run

    def fail(*args, **kwargs):
        raise RuntimeError("stage failed")
    monkeypatch.setattr(engine, "compute_data", fail)
    with pytest.raises(RuntimeError):
        engine.run(config)
    assert os.listdir(tmp) == []
