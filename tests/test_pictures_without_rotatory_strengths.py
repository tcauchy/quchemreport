"""Excited-state pictures do not depend on the rotatory strengths.

Finding 1.9 of the review of 28/11/2026 (validation/revue_complete_20261128/JOURNAL.md):
generate_visualization.output_ES_EDD_and_transition_density skipped a TD model whose rotatory strengths were
None, although it does not use them; its EDD, transition density and dipole pictures, already
computed, were lost. No log of tests/data gives None today (cclib gives the values, or [] when
the log has none), so the case is made from the real H2CO TD log with et_rot set to None.
"""
import glob
import os

import pytest

import quchemreport.execution_engine.engine as engine
from quchemreport.config.config import Config
from quchemreport.visualization_engine import generate_visualization
from quchemreport.utility_services.settings import ImageSettings
from tests.helpers import report_config


@pytest.fixture(scope="module")
def computed(tmp_path_factory):
    """ComputedData of H2CO (OPT + TD, Gaussian), as engine.run passes it to the pictures."""
    out = tmp_path_factory.mktemp("out")
    cfg = report_config([{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True},
                         {"path": "gaussian/h2co/TD.log", "type": "td"}],
                        **{"output.include.wavefunction.MO_analysis.MO_diagrams": False})
    cfg["output"]["output_path"] = str(out)
    captured = {}
    original = (engine.generate_visualization, engine.generate_report)
    engine.generate_visualization = lambda cd, config, flags, settings: captured.update(cd=cd)
    engine.generate_report = lambda *a, **k: None
    try:
        engine.run(Config(**cfg))
    finally:
        engine.generate_visualization, engine.generate_report = original
    return captured["cd"]


def pictures(cd):
    return sorted(os.path.basename(p) for p in glob.glob(os.path.join(cd.metadata.output_dir, "img-*-EDD-*.png"))
                  + glob.glob(os.path.join(cd.metadata.output_dir, "img-*-TDEN-*.png"))
                  + glob.glob(os.path.join(cd.metadata.output_dir, "img-*-TDIP-*.png")))


def test_pictures_drawn_without_rotatory_strengths(computed):
    td = next(i for i, r in enumerate(computed.results.excited_states.et_rot) if r)
    assert pictures(computed) == []                         # the pictures are drawn here only
    computed.results.excited_states.et_rot[td] = None       # as for a log cclib reads no R from
    generate_visualization.output_ES_EDD_and_transition_density(computed, ImageSettings())
    names = pictures(computed)
    assert any("-EDD-S" in n for n in names), names
    assert any("-TDEN-S" in n for n in names), names
