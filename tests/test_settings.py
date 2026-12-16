"""Each report resolves its own options, independent of previous reports (review step 5)."""

import pytest

from quchemreport.config.config import Config
from quchemreport.execution_engine.engine import build_settings
from tests.helpers import report_config


def test_settings_do_not_leak_between_reports(monkeypatch):
    # resources.nproc omitted = the CPUs reserved (engine.resolve_nproc, 15/12/2026): 7, neither the 2 of the
    # first report nor the cores of the machine that runs the tests
    monkeypatch.setenv("SLURM_JOB_ID", "1")
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "7")
    logs = [{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True}]
    first_config = report_config(logs)
    first_config["resources"]["nproc"] = 2
    first_config["output"].update(image_size=600, camera_views=2, spectrum_axis="nm",
                                  spectrum_range=[200, 400], colors={"NTO": {"positive": "teal"}})
    second_config = report_config(logs)
    second_config["resources"].pop("nproc", None)
    first = build_settings(Config(**first_config))
    second = build_settings(Config(**second_config))
    assert first.nproc == 2 and second.nproc == 7
    assert first.images.size == 600 and second.images.size != 600
    assert first.images.camera_views == 2 and second.images.camera_views != 2
    assert first.images.colors.names["NTO"]["positive"] == "teal"
    assert second.images.colors.names["NTO"]["positive"] == "blue-grey"
    assert first.spectra.axis == "wavelength" and second.spectra.axis == "wavenumber"
    assert first.spectra.range_cm == pytest.approx((25000, 50000))
    assert second.spectra.range_cm is None
