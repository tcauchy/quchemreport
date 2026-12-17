"""Gauge of the rotatory strengths of the CD and CPL spectra (audit finding F-SCI-3; rule approved by Thomas Cauchy
on 15/12/2026).

chiroptics.spectrum_rotatory_strengths gives R(velocity) for full linear response (cclib excited_states_method
TD-DFT or RPA) when every state has one, else R(length): Tamm-Dancoff (TDA, CIS), other or unknown methods. Data:
orca6/camphor/TD (ORCA 6.1, TDA), where S2 has R(length) -3.54 and R(velocity) +4.22, and gaussian/camphor/TD
(Gaussian 09, full TD-DFT) (studies/2026-12-06-audits/point_fsci3/gauges.tsv and FINDINGS.md).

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


# --- commit 3/5: the curve of the other gauge and the "gauges disagree" flag (calibrated 14/12/2026, threshold
# parameters.GAUGE_DISAGREEMENT_THRESHOLD; studies/2026-12-06-audits/point_fsci3/calibrate.tsv)

def test_gauge_disagreement_measure():
    import numpy as np
    from quchemreport.data_enrichment.chiroptics import gauge_disagreement, gauges_disagree
    x = np.linspace(-6, 6, 601)
    band = lambda centre, height: height * np.exp(-(x - centre) ** 2)
    main = band(-2, 1.0) + band(2, -0.5)
    assert gauge_disagreement(main, 0.8 * main) == (0.0, None)              # same signs: nothing contradicted
    fraction, where = gauge_disagreement(main, -main)                         # every band contradicted
    assert fraction == pytest.approx(1.0) and x[where] == pytest.approx(-2.0)
    small = gauge_disagreement(main, band(-2, 1.0) + band(2, 0.05))           # the -0.5 band changes sign
    assert small[0] == pytest.approx(0.5, abs=0.01) and gauges_disagree(small[0])
    assert not gauges_disagree(0.067) and gauges_disagree(0.10) and not gauges_disagree(None)
    assert gauge_disagreement(main, None) == (None, None)


def _cd_disagreement(relpath, solver):
    """The measure on the CD curves of the report (default grid and width), as calibrate.py computed it."""
    from quchemreport.data_enrichment import spectra
    from quchemreport.data_enrichment.chiroptics import gauge_disagreement, other_gauge_rotatory_strengths
    from quchemreport.utility_services.parameters import SPECTRUM_FWHM
    es, r_velocity, method, (values, gauge) = _gauge_of(relpath, solver)
    other = other_gauge_rotatory_strengths(es.et_rot, r_velocity, gauge)
    start, end, n = spectra.spectrum_grid(list(es.et_energies), SPECTRUM_FWHM, None)
    curve = lambda r: spectra.gaussian_spectrum(start, end, n, list(es.et_energies),
                                                [spectra.CD_heights(list(es.et_energies), list(r), SPECTRUM_FWHM)],
                                                SPECTRUM_FWHM)[1]
    return gauge_disagreement(curve(values), curve(other))[0]


def test_calibration_values_reproduced():
    # calibrate.tsv: ORCA TDA camphor TD 100.0 %, Gaussian full TD-DFT camphor TD 0.0 %
    assert _cd_disagreement("orca6/camphor/TD.out", "orca") == pytest.approx(1.0)
    assert _cd_disagreement("gaussian/camphor/TD.log", "gaussian") == 0.0


def test_text_file_has_the_column_of_the_other_gauge(tmp_path):
    import numpy as np
    from quchemreport.visualization_engine.spectrum_text import textfile_absorption_and_CD
    x = [20000.0, 30000.0]
    eps, cd, other = np.array([[10.0, 20.0]]), np.array([[1.5, -2.0]]), np.array([[-0.5, -1.0]])
    textfile_absorption_and_CD(x, eps, cd, file_name=str(tmp_path / "a-"), CDother=other, gauge="velocity")
    lines = (tmp_path / "a-UV-Abso-CD-Spectrum.txt").read_text().splitlines()
    assert "R(velocity)" in lines[0] and lines[0].rstrip().endswith("R(length))")
    assert lines[1].split() == ["20000", "500.0", "10.00", "1.50", "-0.50"]
    # without the other gauge the column is still there (fixed format), as nan
    textfile_absorption_and_CD(x, eps, cd, file_name=str(tmp_path / "b-"), CDother=None, gauge="length")
    rows = np.loadtxt(tmp_path / "b-UV-Abso-CD-Spectrum.txt", skiprows=1)
    assert rows.shape == (2, 5) and np.isnan(rows[:, 4]).all()


def test_captions_of_the_dashed_curve():
    from quchemreport.report_generator.excited_states import cd_disagreement_sentence, cpl_disagreement_sentence
    es = SimpleNamespace(spectrum_gauge=["length"], gauge_disagreement=[1.0], gauge_disagreement_cm=[60240.96],
                         CD_gauges_disagree=[True])
    opt = SimpleNamespace(CPL_gauges_disagree=[True], CPL_rotatory_strengths=[[3.11, -3.73]])
    data = SimpleNamespace(derived=SimpleNamespace(excited_states=es, optimized_excited_states=opt))
    assert cd_disagreement_sentence(data, 0) == (
        " Dashed: the curve from R(velocity); the two gauges give opposite signs for a band of 100 % of the largest, "
        "at 166 nm (threshold 10 %): the sign of such bands is uncertain.")
    assert cpl_disagreement_sentence(data, 0) == (
        " Dashed: the curve from R(velocity); the rotatory strength of the emitting state has opposite signs in the "
        "two gauges (R(length) +3.11, R(velocity) -3.73): the sign of the CPL is uncertain.")
    es.CD_gauges_disagree, opt.CPL_gauges_disagree = [False], [False]
    assert cd_disagreement_sentence(data, 0) == "" and cpl_disagreement_sentence(data, 0) == ""


# --- commit 4/5: both dissymmetry factors (Thomas Cauchy, 15/12/2026)

def test_velocity_dipole_strength_gives_the_velocity_oscillator_strength_printed_by_orca():
    """D(velocity) = |p|^2 / dE^2 of chiroptics.dissymmetry_factor_velocity, recovered from g with R = 1, gives
    f(velocity) = 2/3 dE D(velocity) (atomic units), which ORCA prints in "ABSORPTION SPECTRUM VIA TRANSITION
    VELOCITY DIPOLE MOMENTS" (orca6/camphor/TD.out: S2 0.001674141, S3 0.001740915, S5 0.000764702; the
    velocity dipoles are printed with 5 decimals, hence 1 %)."""
    from quchemreport.data_enrichment.chiroptics import dissymmetry_factor_velocity
    from quchemreport.utility_services.units import DIPOLE_STRENGTH_PER_EBOHR2, hartree_from_cm1_cclib
    es = read_steps("orca6/camphor/TD.out", "orca")[-1].results.excited_states
    for k, printed in ((1, 0.001674141), (2, 0.001740915), (4, 0.000764702)):
        d_au = 4.0 / dissymmetry_factor_velocity(1.0, es.et_veldips[k], es.et_energies[k]) / DIPOLE_STRENGTH_PER_EBOHR2
        assert 2.0 / 3.0 * hartree_from_cm1_cclib(es.et_energies[k]) * d_au == pytest.approx(printed, rel=0.01)
    assert dissymmetry_factor_velocity(1.0, [0.0, 0.0, 0.0], 30000.0) is None        # forbidden
    assert dissymmetry_factor_velocity(None, [0.1, 0.0, 0.0], 30000.0) is None


def test_label_gives_both_g():
    from quchemreport.report_generator.excited_states import dissymmetry_label
    both = dissymmetry_label(3.1, -3.7, 0.096, -0.12)
    assert both.startswith(r"$g(\mathrm{length}) = 9.6\times10^{-2}$, $g(\mathrm{velocity}) = -1.2\times10^{-1}$")
    assert "sign uncertain" in both
    assert dissymmetry_label(3.1, None, 0.096, None) == r"$g = 9.6\times10^{-2}$"
    assert dissymmetry_label(None, None, None, None) == ""


# --- commit 5/5: the Tamm-Dancoff paragraph (Thomas Cauchy, 15/12/2026)

def test_tda_paragraph_once_for_the_tamm_dancoff_logs_with_a_chiroptical_spectrum():
    from quchemreport.report_generator.excited_states import tda_chiroptics_logs, tda_chiroptics_note
    from quchemreport.utility_services.naming import cd_spectrum_picture, cpl_spectrum_picture
    drawn = {cd_spectrum_picture(1), cpl_spectrum_picture(2), cd_spectrum_picture(3)}
    pictures = SimpleNamespace(drawn=lambda name: name in drawn)
    data = SimpleNamespace(metadata=SimpleNamespace(log_files=["OPT.out", "TD.out", "OPT_ES1.out", "TD_full.out"]),
                           comp_details=SimpleNamespace(excited_states=SimpleNamespace(
                               method=[None, "TDA", "TDA", "TD-DFT"])))
    logs = tda_chiroptics_logs(data, pictures)
    assert logs == [(1, "TD.out", True), (2, "OPT_ES1.out", False)]       # not the full TD-DFT log
    text = str(tda_chiroptics_note(logs))
    assert text.startswith("The excited states of TD.out, OPT\\_ES1.out were computed with the Tamm{-}Dancoff")
    assert "tda false" in text and "no density difference, transition density, NTO, $\\Lambda$" in text
    assert tda_chiroptics_note([]) is None
