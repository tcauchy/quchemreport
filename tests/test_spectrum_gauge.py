"""Gauge of the rotatory strengths of the CD and CPL spectra (audit finding F-SCI-3; rule approved by Thomas Cauchy
on 15/12/2026).

chiroptics.spectrum_rotatory_strengths gives R(velocity) for full linear response (cclib excited_states_method
TD-DFT or RPA) when every state has one, else R(length): Tamm-Dancoff (TDA, CIS), other or unknown methods. Data:
orca6/camphor/TD (ORCA 6.1, TDA), where S2 has R(length) -3.54 and R(velocity) +4.22, and gaussian/camphor/TD
(Gaussian 09, full TD-DFT) (validation/audits_20261206/point_fsci3/gauges.tsv and FINDINGS.md).

Run (see tests/README.md): tests/run_tests.sh -k spectrum_gauge
"""
from types import SimpleNamespace

import pytest

from quchemreport.data_enrichment.chiroptics import rotatory_strengths_velocity, spectrum_rotatory_strengths
from quchemreport.report_generator.excited_states import cd_gauge_sentence
from tests.helpers import read_steps


def test_velocity_for_full_linear_response_only():
    for method in ("TD-DFT", "RPA"):
        assert spectrum_rotatory_strengths([1.0, -2.0], [0.5, 3.0], method) == ([0.5, 3.0], "velocity")
    # Tamm-Dancoff, other and unknown methods: the length gauge
    for method in ("TDA", "CIS", "EOM-CCSD", None):
        assert spectrum_rotatory_strengths([1.0, -2.0], [0.5, 3.0], method) == ([1.0, -2.0], "length")
    # one state without a velocity value: the whole log in the length gauge, never a mix
    assert spectrum_rotatory_strengths([1.0, -2.0], [0.5, None], "TD-DFT") == ([1.0, -2.0], "length")
    assert spectrum_rotatory_strengths([1.0, -2.0], None, "TD-DFT") == ([1.0, -2.0], "length")
    assert spectrum_rotatory_strengths(None, None, "TD-DFT") == (None, None)


def _gauge_of(relpath, solver):
    m = read_steps(relpath, solver)[-1]
    es = m.results.excited_states
    r_velocity = rotatory_strengths_velocity(es.et_energies, es.et_veldips, es.et_magdips)
    method = m.comp_details.excited_states.method
    return es, r_velocity, method, spectrum_rotatory_strengths(es.et_rot, r_velocity, method)


def test_orca_tda_camphor_spectrum_in_the_length_gauge():
    es, r_velocity, method, (values, gauge) = _gauge_of("orca6/camphor/TD.out", "orca")
    assert method == "TDA"
    assert gauge == "length"
    assert values == list(es.et_rot)
    # S2: opposite signs in the two gauges (TDA); the spectrum keeps R(length), the closer to full TD-DFT
    assert es.et_rot[1] == pytest.approx(-3.54, abs=0.01)
    assert r_velocity[1] == pytest.approx(4.22, abs=0.01)


def test_gaussian_full_tddft_camphor_spectrum_in_the_velocity_gauge():
    es, r_velocity, method, (values, gauge) = _gauge_of("gaussian/camphor/TD.log", "gaussian")
    assert method == "TD-DFT"
    assert gauge == "velocity"
    assert values == r_velocity


@pytest.mark.parametrize("gauge, method, expected", [
    ("velocity", "TD-DFT", "velocity gauge, R(velocity), which does not depend on the origin."),
    ("length", "TDA", "origin of the program: with the Tamm-Dancoff approximation (TDA), R(velocity) is farther "
                      "from full TD-DFT."),
    ("length", "CIS", "approximation (CIS), R(velocity) is farther from full TD-HF."),
    ("length", "TD-DFT", "origin of the program; the log gives no velocity transition dipoles."),
    ("length", None, "length gauge, R(length), which depends on the origin of the program."),
])
def test_caption_names_the_gauge_and_its_reason(gauge, method, expected):
    data = SimpleNamespace(derived=SimpleNamespace(excited_states=SimpleNamespace(spectrum_gauge=[gauge])),
                           comp_details=SimpleNamespace(excited_states=SimpleNamespace(method=[method])))
    assert cd_gauge_sentence(data, 0).endswith(expected)
