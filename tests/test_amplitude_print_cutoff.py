"""Printing cutoff of the excitation amplitudes in the computational details (point 2b, 08/12/2026).

The completeness warning stays at 0.99 (docs/decisions/2026-12-08-amplitude-threshold.md); the
computational details give the cutoff below which each log does not print its amplitudes, read
from the input echo that cclib stores (scanlog.amplitude_print_cutoff), checked against the
amplitudes (excited_states.checked_print_cutoff) and written by
computational_details.print_cutoff_label. Real logs of tests/data: Gaussian 09 printed by default
and with IOp(9/40=4), ORCA 6.1 by default and with tprint 1e-6.
"""
import numpy as np
import pytest

from quchemreport.data_enrichment.excited_states import checked_print_cutoff, smallest_printed_amplitude
from quchemreport.parser_engine.scanlog import amplitude_print_cutoff
from quchemreport.report_generator.computational_details import print_cutoff_label
from quchemreport.utility_services import messages
from tests.helpers import read_steps


def gaussian(route):
    return amplitude_print_cutoff({"package": "Gaussian", "keywords": [route]})


def orca(contents):
    return amplitude_print_cutoff({"package": "ORCA", "keywords": ["PBE0"], "input_file_contents": contents})


@pytest.mark.parametrize("route, value, source", [
    ("#p PBE1PBE/6-31G(d) td=(nstates=5)", 0.1, None),
    ("#p PBE1PBE/6-31G(d) td=(nstates=5) IOp(9/40=4) nosymm", 1e-4, "IOp(9/40=4)"),
    ("#p PBE1PBE td=(nstates=5) iop(9/40=3,9/41=5)", 1e-3, "IOp(9/40=3)"),
    ("#p PBE1PBE td=(nstates=5) IOp(9/41=5) IOp(9/40=5)", 1e-5, "IOp(9/40=5)"),
    ("#p PBE1PBE td=(nstates=5) IOp(9/40=0)", 0.1, None),       # 0: Gaussian's default
    ("#p PBE1PBE td=(nstates=5) IOp(3/40=4)", 0.1, None),       # another overlay
])
def test_gaussian_cutoff_is_read_from_the_route(route, value, source):
    cutoff = gaussian(route)
    assert cutoff["quantity"] == "abs" and cutoff["value"] == pytest.approx(value) and cutoff["source"] == source


@pytest.mark.parametrize("contents, value, source", [
    ("! PBE0\n%tddft\n nroots 5\n printlevel 3\nend\n", 0.01, None),
    ("! PBE0\n%tddft\n nroots 10\n tda true\n tprint 1e-6\nend\n", 1e-6, "tprint 1e-6"),
    ("! PBE0\n%TDDFT NRoots 5 TPrint 1E-4 END\n", 1e-4, "tprint 1E-4"),
    ("! PBE0\n%cis\n nroots 5\n tprint 0.001\nend\n", 1e-3, "tprint 0.001"),
    ("! PBE0\n%scf\n tprint 1e-6\nend\n%tddft nroots 5 end\n", 0.01, None),   # not the TD block
])
def test_orca_cutoff_is_read_from_the_tddft_block(contents, value, source):
    cutoff = orca(contents)
    assert cutoff["quantity"] == "weight" and cutoff["value"] == pytest.approx(value) and cutoff["source"] == source


def test_other_programs_have_no_cutoff():
    assert amplitude_print_cutoff({"package": "GAMESS", "keywords": []}) is None


@pytest.mark.parametrize("path, solver, quantity, value, smallest", [
    # smallest printed amplitude, as in the log (Gaussian restricted: cclib's value / sqrt(2))
    ("gaussian/h2co/TD.log", "gaussian", "abs", 0.1, 0.30446),
    ("gaussian/h2co/TD_full.log", "gaussian", "abs", 1e-4, 1.0e-4),
    ("gaussian/hcfclbr/TD.log", "gaussian", "abs", 0.1, 0.10696),   # 33 -> 37 in the log
    ("gaussian/o2/TD.log", "gaussian", "abs", 0.1, None),            # unrestricted: as printed
    ("orca6/h2co/TD.out", "orca", "weight", 0.01, None),
    ("orca6/hcfclbr/TD_tda.out", "orca", "weight", 1e-6, None),
])
def test_real_logs_agree_with_their_cutoff(path, solver, quantity, value, smallest):
    model = read_steps(path, solver)[-1]
    cutoff = model.comp_details.excited_states.amplitude_print_cutoff
    assert cutoff["quantity"] == quantity and cutoff["value"] == pytest.approx(value)
    es = model.results.excited_states
    package = model.comp_details.general.package
    least = smallest_printed_amplitude(es.et_transitions, es.et_deexcitations, package)
    if smallest is not None:
        assert least == pytest.approx(smallest, abs=1e-5)
    printed = least * least if quantity == "weight" else least
    assert printed >= value - 1e-5
    assert checked_print_cutoff(cutoff, es.et_transitions, es.et_deexcitations, package, path) == cutoff


def test_logs_without_finite_amplitudes_have_none():
    # ORCA full TD-DFT prints the weights only: cclib gives NaN amplitudes
    model = read_steps("orca6/h2co/TD_noTDA.out", "orca")[-1]
    es = model.results.excited_states
    assert checked_print_cutoff(model.comp_details.excited_states.amplitude_print_cutoff, es.et_transitions,
                                es.et_deexcitations, "orca", "TD_noTDA.out") is None
    # no excited state: no cutoff read
    assert read_steps("gaussian/h2co/OPT.log")[-1].comp_details.excited_states.amplitude_print_cutoff is None


def test_restricted_gaussian_amplitudes_are_compared_as_printed():
    # h2co S4, 5->11: 0.07329 in the log printed with IOp(9/40=4), 0.1036 in cclib (x sqrt(2)): below
    # the default cutoff 0.1 although cclib's value is above it
    transitions = [[((4, 0), (10, 0), 0.07329 * np.sqrt(2)), ((6, 0), (8, 0), 0.63003 * np.sqrt(2))]]
    assert smallest_printed_amplitude(transitions, [[]], "gaussian") == pytest.approx(0.07329)
    assert smallest_printed_amplitude(transitions, [[]], "orca") == pytest.approx(0.07329 * np.sqrt(2))
    unrestricted = [[((4, 1), (10, 1), 0.12)]]
    assert smallest_printed_amplitude(unrestricted, [[]], "gaussian") == pytest.approx(0.12)


def test_an_amplitude_below_the_cutoff_read_gives_the_smallest_with_a_warning(monkeypatch):
    warnings = []
    monkeypatch.setattr(messages, "warning", lambda text: warnings.append(text))
    transitions = [[((4, 0), (10, 0), 0.07329 * np.sqrt(2))]]
    cutoff = {"quantity": "abs", "value": 0.1, "source": None}
    checked = checked_print_cutoff(cutoff, transitions, [[]], "gaussian", "TD.log")
    assert checked == {"quantity": "abs", "value": pytest.approx(0.07329), "source": "smallest printed amplitude"}
    assert len(warnings) == 1 and "TD.log" in warnings[0] and "0.07329" in warnings[0]


@pytest.mark.parametrize("cutoff, label", [
    ({"quantity": "abs", "value": 0.1, "source": None}, r"amplitudes printed: $|c| > 0.1$ (default)"),
    ({"quantity": "abs", "value": 1e-4, "source": "IOp(9/40=4)"},
     r"amplitudes printed: $|c| > 10^{-4}$ (IOp(9/40=4))"),
    ({"quantity": "weight", "value": 0.01, "source": None},
     r"amplitudes printed: weight $c^2 > 0.01$ (default tprint)"),
    ({"quantity": "weight", "value": 1e-6, "source": "tprint 1e-6"},
     r"amplitudes printed: weight $c^2 > 10^{-6}$ (tprint 1e{-}6)"),   # escape_latex: "-" -> "{-}"
    ({"quantity": "weight", "value": 2e-5, "source": "tprint 2e-5"},
     r"amplitudes printed: weight $c^2 > 2 \times 10^{-5}$ (tprint 2e{-}5)"),
    ({"quantity": "abs", "value": 0.07329, "source": "smallest printed amplitude"},
     r"smallest printed amplitude $|c| = 0.07329$"),
    (None, None),
])
def test_label(cutoff, label):
    assert print_cutoff_label(cutoff) == label
