"""What the printing cutoff of the excitation amplitudes makes approximate (Thomas Cauchy's rule of 14/12/2026).

Gaussian prints the amplitudes |c| > 10^-N (IOp(9/40=N), default 0.1), ORCA the weights c^2 > tprint (default
0.01). Measured on Gaussian full TD-DFT and TDA and ORCA TDA logs printed with every amplitude
(studies/2026-12-14-full-tddft-printing-cutoff): above |c| = 1e-3 (ORCA tprint 1e-6) the density differences,
Lambda, d_CT, the norm and the NTO are approximate; above 1e-4 (ORCA tprint 1e-8) the transition densities.
The rule (excited_states.printing_limits) is said in the status of the sections (section_status._printing_limits)
and in the captions (printing_cutoff_sentence). Real logs of tests/data.
"""
import types

import pytest

from quchemreport.data_enrichment import section_status
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.data_enrichment.excited_states import checked_print_cutoff, printing_limits
from quchemreport.report_generator.excited_states import printing_cutoff_sentence
from quchemreport.utility_services.computed_data import PrintingLimits
from tests.helpers import read_steps


def _cutoff(quantity, value):
    return {"quantity": quantity, "value": value, "source": None}


@pytest.mark.parametrize("quantity, value, package, values, transition_density", [
    ("abs", 0.1, "gaussian", True, True),          # Gaussian default
    ("abs", 0.01, "gaussian", True, True),
    ("abs", 1e-3, "gaussian", False, True),        # IOp(9/40=3)
    ("weight", 0.01, "orca", True, True),          # ORCA default tprint: |c| 0.1
    ("weight", 1e-6, "orca", False, True),         # tprint 1e-6: |c| 1e-3, counted as 1e-3 despite rounding
])
def test_two_thresholds(quantity, value, package, values, transition_density):
    limits = printing_limits(_cutoff(quantity, value), package)
    assert limits == PrintingLimits(cutoff=value, quantity=quantity, package=package, values=values,
                                    transition_density=transition_density)


@pytest.mark.parametrize("cutoff", [
    _cutoff("abs", 1e-4),            # IOp(9/40=4)
    _cutoff("abs", 1e-5),
    _cutoff("weight", 1e-8),         # ORCA tprint 1e-8: |c| 1e-4
    None,                            # no finite amplitude (ORCA without TDA: weights only)
])
def test_nothing_is_approximate(cutoff):
    assert printing_limits(cutoff, "gaussian") is None


@pytest.mark.parametrize("path, solver, values, transition_density", [
    ("gaussian/h2co/TD.log", "gaussian", True, True),             # full TD-DFT, default printing
    ("gaussian/o2/OPT_ES1_TDA.log", "gaussian", True, True),      # TDA, default printing
    ("gaussian/h2co/TD_full.log", "gaussian", None, None),        # IOp(9/40=4)
    ("orca6/h2co/TD.out", "orca", True, True),                    # default tprint 0.01
    ("orca6/hcfclbr/TD_tda.out", "orca", False, True),            # tprint 1e-6
    ("orca6/h2co/TD_noTDA.out", "orca", None, None),              # weights only: no signed amplitude
])
def test_real_logs(path, solver, values, transition_density):
    model = [m for m in read_steps(path, solver) if m.results.excited_states.et_transitions][-1]
    details, es = model.comp_details.excited_states, model.results.excited_states
    package = model.comp_details.general.package
    cutoff = checked_print_cutoff(details.amplitude_print_cutoff, es.et_transitions, es.et_deexcitations, package,
                                  path)
    limits = printing_limits(cutoff, package)
    if values is None:
        assert limits is None
    else:
        assert (limits.values, limits.transition_density) == (values, transition_density)


def _computed(limits, edd=(), nto=(), emission=(), no_dipole=()):
    """ComputedData with the fields that section_status._printing_limits reads, one entry per log; no_dipole:
    logs without transition dipole (triplets of a restricted calculation: no transition density picture)."""
    n = len(limits)
    dipoles = [None if i in no_dipole else [{"dipole": [0.0, 0.0, 1.0]}] for i in range(n)]
    return types.SimpleNamespace(
        metadata=types.SimpleNamespace(log_files=[f"log{i}.log" for i in range(n)]),
        comp_details=types.SimpleNamespace(excited_states=types.SimpleNamespace(printing_limits=list(limits))),
        derived=types.SimpleNamespace(
            section_status=None,
            excited_states=types.SimpleNamespace(ES_densities=[[1] if i in edd else None for i in range(n)],
                                                 nto_pairs=[[1] if i in nto else None for i in range(n)],
                                                 transition_dipoles=dipoles),
            optimized_excited_states=types.SimpleNamespace(
                ES_densities=[[1] if i in emission else None for i in range(n)], transition_dipoles=dipoles)))


def _config():
    frequencies = types.SimpleNamespace(thermo_data=False, IR_spectrum=False)
    return types.SimpleNamespace(output=types.SimpleNamespace(include=types.SimpleNamespace(frequencies=frequencies)))


def _statuses(computed, section):
    return [(s.status, s.reason, s.log_file) for s in computed.derived.section_status if s.section == section]


@pytest.fixture
def present(monkeypatch):
    monkeypatch.setattr(section_status, "_present", lambda cd, section: section in ("excited_states", "nto",
                                                                                     "emission"))
    monkeypatch.setattr(section_status, "_incomplete_amplitudes", lambda cd: [])
    monkeypatch.setattr(section_status, "_not_drawn", lambda cd, section: [])


def test_default_printing_makes_every_part_approximate(present):
    computed = _computed([None, PrintingLimits(0.1, "abs", "gaussian", True, True)], edd={1}, nto={1}, emission={1})
    section_status.finalize(computed, ComputeFlags(), _config())
    below = "amplitudes below 0.1 not printed (IOp(9/40=4) prints them)"
    assert _statuses(computed, "excited_states") == [
        ("approximate", f"density differences, Lambda, d_CT and q_CT and transition densities: {below}", "log1.log")]
    assert _statuses(computed, "nto") == [("approximate", f"NTO: {below}", "log1.log")]
    assert _statuses(computed, "emission") == [
        ("approximate", f"emission density difference, Lambda, d_CT and q_CT and transition densities: {below}",
         "log1.log")]


def test_iop_9_40_3_makes_only_the_transition_densities_approximate(present):
    computed = _computed([PrintingLimits(1e-3, "abs", "gaussian", False, True)], edd={0}, nto={0})
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed, "excited_states") == [
        ("approximate", "transition densities: amplitudes below 0.001 not printed (IOp(9/40=4) prints them)", "log0.log")]
    assert _statuses(computed, "nto") == [("computed", None, None)]


def test_transition_densities_count_only_when_drawn(present):
    computed = _computed([PrintingLimits(1e-3, "abs", "gaussian", False, True)], edd={0})
    section_status.finalize(computed, ComputeFlags(draw_ES_EDD_pictures=False), _config())
    assert _statuses(computed, "excited_states") == [("computed", None, None)]


def test_a_log_without_transition_density_picture_has_only_its_values_approximate(present):
    # h2co TD_T.log: triplets of a restricted calculation, no transition dipole, no picture
    computed = _computed([PrintingLimits(0.1, "abs", "gaussian", True, True)], edd={0}, no_dipole={0})
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed, "excited_states") == [
        ("approximate", "density differences, Lambda, d_CT and q_CT: amplitudes below 0.1 not printed "
                        "(IOp(9/40=4) prints them)", "log0.log")]


def test_orca_reason_states_the_weight(present):
    computed = _computed([PrintingLimits(1e-6, "weight", "orca", False, True)], edd={0})
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed, "excited_states") == [
        ("approximate", "transition densities: amplitudes of weight below 1e-06 not printed (tprint 1e-8 in the "
                        "%tddft block prints them)", "log0.log")]


def test_caption_sentence():
    # Thomas Cauchy's wording, with the cutoff found in the log and the keyword of its program
    assert printing_cutoff_sentence(PrintingLimits(0.1, "abs", "gaussian", True, True)) == (
        "Amplitudes below 0.1 not printed: approximate shapes; for more resilient results print in Gaussian every "
        "amplitude with IOp(9/40=4).")
    assert printing_cutoff_sentence(PrintingLimits(0.01, "weight", "orca", True, True)) == (
        "Amplitudes of weight below 0.01 not printed: approximate shapes; for more resilient results print in ORCA "
        "every amplitude with tprint 1e-8 in the %tddft block.")
