"""Gaussian full TD-DFT printed above a cutoff (Thomas Cauchy's rule of 14/12/2026).

Full TD-DFT has de-excitation amplitudes Y, which Gaussian prints, like X, only above the printing cutoff
(IOp(9/40=N): |c| > 10^-N, default 0.1). Measured on 65 states of 7 Gaussian logs printed with IOp(9/40=4)
(studies/2026-12-14-full-tddft-printing-cutoff): above 1e-3 the density differences, Lambda, d_CT, the norm
and the NTO are approximate; above 1e-4 the transition densities. The method is the one cclib reads in the
output (metadata excited_states_method, scanlog.full_tddft), the rule applied by excited_states.printing_limits, said in the status of the sections
(section_status._printing_limits) and in the captions (printing_cutoff_sentence). Real logs of tests/data.
"""
import types

import pytest

from quchemreport.data_enrichment import section_status
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.data_enrichment.excited_states import checked_print_cutoff, printing_limits
from quchemreport.parser_engine.scanlog import full_tddft
from quchemreport.report_generator.excited_states import printing_cutoff_sentence
from quchemreport.utility_services.computed_data import PrintingLimits
from tests.helpers import read_steps


@pytest.mark.parametrize("method, expected", [
    ("TD-DFT", True), ("RPA", True),            # de-excitations Y
    ("TDA", False), ("CIS", False),
    ("EOM-CCSD", None), (None, None),
])
def test_full_tddft_is_the_method_read_by_cclib(method, expected):
    metadata = {"package": "Gaussian", "keywords": ["#p td=(nstates=3) b3lyp/sto-3g"]}
    if method is not None:
        metadata["excited_states_method"] = method
    assert full_tddft(metadata) is expected


def test_other_programs_are_not_read():
    assert full_tddft({"package": "ORCA", "keywords": ["PBE0 def2-SVP"], "excited_states_method": "TD-DFT"}) is None


@pytest.mark.parametrize("cutoff, values, transition_density", [
    (0.1, True, True),          # default printing
    (0.01, True, True),
    (1e-3, False, True),        # IOp(9/40=3)
])
def test_two_thresholds(cutoff, values, transition_density):
    limits = printing_limits({"quantity": "abs", "value": cutoff, "source": None}, True)
    assert limits == PrintingLimits(cutoff=cutoff, values=values, transition_density=transition_density)


@pytest.mark.parametrize("cutoff, full", [
    ({"quantity": "abs", "value": 1e-4, "source": "IOp(9/40=4)"}, True),     # every amplitude that matters
    ({"quantity": "abs", "value": 0.1, "source": None}, False),              # TDA or CIS: no Y
    ({"quantity": "abs", "value": 0.1, "source": None}, None),
    ({"quantity": "weight", "value": 0.01, "source": None}, True),           # ORCA (tprint): not this rule
    (None, True),                                                            # no finite amplitude
])
def test_nothing_is_approximate(cutoff, full):
    assert printing_limits(cutoff, full) is None


@pytest.mark.parametrize("path, solver, full, values, transition_density", [
    ("gaussian/h2co/TD.log", "gaussian", True, True, True),
    ("gaussian/h2co/TD_full.log", "gaussian", True, None, None),       # IOp(9/40=4)
    ("gaussian/o2/OPT_ES1_TDA.log", "gaussian", False, None, None),
    ("orca6/h2co/TD.out", "orca", None, None, None),
])
def test_real_logs(path, solver, full, values, transition_density):
    model = [m for m in read_steps(path, solver) if m.results.excited_states.et_transitions][-1]
    details, es = model.comp_details.excited_states, model.results.excited_states
    assert details.full_tddft is full
    cutoff = checked_print_cutoff(details.amplitude_print_cutoff, es.et_transitions, es.et_deexcitations,
                                  model.comp_details.general.package, path)
    limits = printing_limits(cutoff, details.full_tddft)
    if values is None:
        assert limits is None
    else:
        assert (limits.values, limits.transition_density) == (values, transition_density)


def test_the_step_after_link1_is_full_tddft_too():
    steps = [m for m in read_steps("gaussian/h2co/OPT_FREQ_ES1.log") if m.results.excited_states.et_transitions]
    assert steps and all(m.comp_details.excited_states.full_tddft is True for m in steps)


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
    computed = _computed([None, PrintingLimits(0.1, True, True)], edd={1}, nto={1}, emission={1})
    section_status.finalize(computed, ComputeFlags(), _config())
    below = "amplitudes below 0.1 not printed (full TD-DFT; IOp(9/40=4) prints them)"
    assert _statuses(computed, "excited_states") == [
        ("approximate", f"density differences, Lambda, d_CT and q_CT and transition densities: {below}", "log1.log")]
    assert _statuses(computed, "nto") == [("approximate", f"NTO: {below}", "log1.log")]
    assert _statuses(computed, "emission") == [
        ("approximate", f"emission density difference, Lambda, d_CT and q_CT and transition densities: {below}",
         "log1.log")]


def test_iop_9_40_3_makes_only_the_transition_densities_approximate(present):
    computed = _computed([PrintingLimits(1e-3, False, True)], edd={0}, nto={0})
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed, "excited_states") == [
        ("approximate", "transition densities: amplitudes below 0.001 not printed (full TD-DFT; IOp(9/40=4) "
                        "prints them)", "log0.log")]
    assert _statuses(computed, "nto") == [("computed", None, None)]


def test_transition_densities_count_only_when_drawn(present):
    computed = _computed([PrintingLimits(1e-3, False, True)], edd={0})
    section_status.finalize(computed, ComputeFlags(draw_ES_EDD_pictures=False), _config())
    assert _statuses(computed, "excited_states") == [("computed", None, None)]


def test_a_log_without_transition_density_picture_has_only_its_values_approximate(present):
    # h2co TD_T.log: triplets of a restricted calculation, no transition dipole, no picture
    computed = _computed([PrintingLimits(0.1, True, True)], edd={0}, no_dipole={0})
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed, "excited_states") == [
        ("approximate", "density differences, Lambda, d_CT and q_CT: amplitudes below 0.1 not printed (full "
                        "TD-DFT; IOp(9/40=4) prints them)", "log0.log")]


def test_caption_sentence():
    # Thomas Cauchy's wording, with the cutoff found in the log
    assert printing_cutoff_sentence(0.1) == ("Amplitudes below 0.1 not printed: approximate shapes; for more "
                                             "resilient results print in Gaussian every amplitude with "
                                             "IOp(9/40=4).")
