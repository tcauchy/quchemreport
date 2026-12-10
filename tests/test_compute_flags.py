"""Flags of the computations and of the pictures from output.include (data_enrichment.compute_flags)."""

from quchemreport.config.config import Config
from quchemreport.data_enrichment.compute_flags import resolve_compute_flags
from tests.helpers import report_config


def flags(**options):
    return resolve_compute_flags(Config(**report_config([{"path": "gaussian/h2co/OPT.log", "type": "opt",
                                                           "reference": True}], **options)))


def test_density_difference_pictures_follow_their_option():
    """Since 10/12/2026 (point_layout/PLAN.md, Thomas Cauchy): the grids of the excited states are
    computed for the transitions (Lambda, d_CT, q_CT), but their pictures (EDD, transition density and
    dipole) are drawn only with electron_density_difference; 21 pictures were drawn and not shown for
    H2CO before."""
    f = flags(**{"output.include.excited_states.transitions": True,
                 "output.include.excited_states.electron_density_difference": False,
                 "output.include.optimized_excited_states.transitions": True,
                 "output.include.optimized_excited_states.electron_density_difference": False})
    assert f.compute_ES_transitions_and_EDD and not f.draw_ES_EDD_pictures
    assert f.compute_optimized_ES_transitions_and_EDD and not f.draw_optimized_ES_EDD_pictures
    f = flags(**{"output.include.excited_states.electron_density_difference": True,
                 "output.include.optimized_excited_states.electron_density_difference": True})
    assert f.draw_ES_EDD_pictures and f.draw_optimized_ES_EDD_pictures
