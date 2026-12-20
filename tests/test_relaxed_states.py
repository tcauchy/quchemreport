"""Adiabatic, 0-0 and vertical energies of the optimized excited states (audit finding F-SCI-6, 17/12/2026).

The expected values are read in the text of the logs, not through cclib: Gaussian "SCF Done", "Total Energy, E(TD-HF/TD-KS)",
"Excited State 1:" and "Sum of electronic and zero-point Energies"; ORCA FINAL SINGLE POINT ENERGY (the optimized state in a
TD job).
"""
import contextlib
import gzip
import io
import os
import re
import tempfile
from types import SimpleNamespace

import pytest
from pylatex import Section

from quchemreport.config.config import Config
from quchemreport.data_enrichment import compute, relaxed_states
from quchemreport.parser_engine.scanlog import process_logfile_list, step_types
from quchemreport.quality_check_engine import conformity
from quchemreport.data_enrichment.optimized_excited_states import compute_optimized_state_energies
from quchemreport.report_generator import export_json
from quchemreport.report_generator.optimized_excited_states import render_relaxed_states
from quchemreport.utility_services.computed_data import init_computed_data
from tests.datafiles import DATA
from tests.helpers import read_steps, report_config

EV = 27.211386245988      # CODATA 2022


def text(relpath):
    with gzip.open(os.path.join(DATA, relpath + ".gz"), "rt") as fd:
        return fd.read()


def last(pattern, relpath):
    return float(re.findall(pattern, text(relpath))[-1])


def scf(relpath):
    return last(r"SCF Done:\s+E\(\S+\) =\s+(-?\d+\.\d+)", relpath)


def e_td(relpath):
    return last(r"Total Energy, E\(TD-HF/TD-KS\) =\s+(-?\d+\.\d+)", relpath)


def excitation(relpath, number=1):
    """Energy (eV) of the state printed by Gaussian, at the last geometry."""
    return last(rf"Excited State\s+{number}:.*?(\d+\.\d+) eV", relpath)


def final_energy(relpath):
    return last(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", relpath)


def computed(logs, change=None, forced_types=False):
    """ComputedData with the relaxed states of logs, a list of (path, types); the first one is the reference, the
    optimized state is the first of its log (none for sp_es, as in the YAML file). change(computed_data): alter the parsed values before the computation.

    The types of each step are given as the program gives them (scanlog.step_types: step k the k-th type); until
    21/12/2026 this helper gave every step the whole list, so that the tests of the multi-step files did not follow
    the reading of the program (Codex review of ce581b5, finding F3). The log names have no step: see
    test_link1_file_read_from_the_yaml_file for the names of the program. forced_types: every step gets the whole list,
    unchecked, for the tests of a guard after the reading against types that the reading now refuses."""
    models = []
    for k, (path, types) in enumerate(logs):
        steps = read_steps(path, "gaussian" if path.startswith("gaussian") else "orca")
        given = [list(types)] * len(steps) if forced_types else \
            step_types(list(types), [m.metadata.kinds_read for m in steps], path)
        for model, step_type in zip(steps, given):
            model.comp_details.general.job_type, model.metadata.config_idx = step_type, k
            model.metadata.log_file = os.path.basename(path)
            models.append(model)
    config = SimpleNamespace(logfiles=[SimpleNamespace(excited_state_number=1 if any("_es" in t and t != "sp_es" for t in types) else None)
                                       for _, types in logs])
    cd = init_computed_data(len(models))
    cd.metadata.log_files = [m.metadata.log_file for m in models]
    cd.metadata.ref_log_file_idx = 0
    with contextlib.redirect_stdout(io.StringIO()):
        compute.extract_simple_data(models, models[0], cd)
        if change:
            change(cd)
        compute_optimized_state_energies(cd, models, config)
        relaxed_states.compute_relaxed_states(cd, config, [m.metadata.config_idx for m in models])
    return cd


def states(cd):
    return {s.state: s for s in cd.derived.optimized_excited_states.relaxed_states}


def table(cd):
    section = Section("x")
    assert render_relaxed_states(section, cd)
    return section.dumps().replace("{-}", "-")


A = "gaussian/acetone/"
ACETONE = [(A + "OPT.log", ["opt"]), (A + "FREQ.log", ["freq"]), (A + "TD.log", ["td"]), (A + "TD_T.log", ["td"]),
           (A + "OPT_ES1.log", ["opt_es"]), (A + "OPT_ET1.log", ["opt_es"])]
H = "gaussian/h2co/"
H2CO = [(H + "OPT.log", ["opt"]), (H + "FREQ.log", ["freq"]), (H + "TD.log", ["td"]), (H + "OPT_ES1.log", ["opt_es"]),
        (H + "FREQ_ES1.log", ["freq_es"])]


def test_acetone_gaussian():
    cd = computed(ACETONE)
    s1, t1 = states(cd)["S1"], states(cd)["T1"]
    # 2e-4 eV: the excitation energies are printed with 4 decimals
    assert s1.adiabatic == pytest.approx((e_td(A + "OPT_ES1.log") - scf(A + "OPT.log")) * EV, abs=2e-4)      # 3.964
    assert s1.vertical_absorption == pytest.approx(excitation(A + "TD.log"), abs=1e-4)                         # 4.456
    assert s1.vertical_emission == pytest.approx(excitation(A + "OPT_ES1.log"), abs=1e-4)                      # 3.122
    assert s1.stokes_shift == pytest.approx(excitation(A + "TD.log") - excitation(A + "OPT_ES1.log"), abs=2e-4)
    assert t1.adiabatic == pytest.approx((e_td(A + "OPT_ET1.log") - scf(A + "OPT.log")) * EV, abs=2e-4)
    assert t1.vertical_absorption == pytest.approx(excitation(A + "TD_T.log"), abs=1e-4)
    assert t1.stokes_shift is None and "stokes_shift" not in t1.reasons         # S0 -> T1 is not observed
    assert cd.derived.optimized_excited_states.s1_t1_gap == pytest.approx(
        (e_td(A + "OPT_ES1.log") - e_td(A + "OPT_ET1.log")) * EV, abs=2e-4)                                     # 0.776
    assert s1.zero_zero is None and s1.reasons["zero_zero"] == "no frequencies of S1 at this geometry"


def test_acetone_orca():
    d = "orca7/acetone/"
    cd = computed([(d + "OPT_FREQ.out", ["opt", "freq"]), (d + "TD.out", ["td"]), (d + "OPT_ES1.out", ["opt_es"]),
                   (d + "OPT_ET1.out", ["opt_es"])])
    s1, t1 = states(cd)["S1"], states(cd)["T1"]
    ground = final_energy(d + "OPT_FREQ.out")
    assert s1.adiabatic == pytest.approx((final_energy(d + "OPT_ES1.out") - ground) * EV, abs=2e-4)
    assert t1.adiabatic == pytest.approx((final_energy(d + "OPT_ET1.out") - ground) * EV, abs=2e-4)
    assert t1.vertical_absorption is None and "no excited-state calculation with T1" in t1.reasons["vertical_absorption"]


def test_optimization_and_frequencies_make_one_state_and_a_saddle_point_has_no_0_0_energy():
    """S1 of planar formaldehyde: one imaginary frequency."""
    cd = computed(H2CO)
    assert len(cd.derived.optimized_excited_states.relaxed_states) == 1
    s1 = states(cd)["S1"]
    assert s1.log_file == "OPT_ES1.log" and s1.adiabatic is not None
    assert s1.zero_zero is None and "S1 has an imaginary frequency (560i cm-1)" in s1.reasons["zero_zero"]


def test_0_0_energy_of_acetone():
    """S1 is a minimum: 0-0 = difference of the sums E + ZPE printed by Gaussian (6 decimals in hartree for S1; FREQ.log of
    the ground state also)."""
    pattern = r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)"
    cd = computed(ACETONE + [(A + "FREQ_ES1.log", ["freq_es"])])
    s1 = states(cd)["S1"]
    assert len(cd.derived.optimized_excited_states.relaxed_states) == 2 and s1.log_file == "OPT_ES1.log"
    assert s1.zero_zero == pytest.approx((last(pattern, A + "FREQ_ES1.log") - last(pattern, A + "FREQ.log")) * EV, abs=2e-4)
    assert s1.zero_zero == pytest.approx(3.905, abs=1e-3) and s1.zero_zero < s1.adiabatic
    assert "&3.964&3.905 (317 nm)&" in table(cd)


ACETONE_SCALED_S0 = [(A + "FREQ_scaled097.log", ["freq"]) if path == A + "FREQ.log" else (path, types) for path, types in ACETONE]


def test_no_0_0_energy_from_two_scale_factors():
    """F-SCI-5 step 3 (19/12/2026): the ground state with frequencies scaled by 0.97 (Freq=ReadIsotopes) and S1 unscaled.
    Until then the 0-0 energy subtracted the two zero-point energies: too high by the difference of the zero-point energies
    of the ground state printed in the two logs (0.069 eV)."""
    zpe = r"Zero-point correction=\s+(\d+\.\d+)"
    assert re.search(r"Thermochemistry will use frequencies scaled by 0\.9700\.", text(A + "FREQ_scaled097.log"))
    assert "Thermochemistry will use frequencies scaled" not in text(A + "FREQ_ES1.log")
    error = (last(zpe, A + "FREQ.log") - last(zpe, A + "FREQ_scaled097.log")) * EV
    assert error == pytest.approx(0.069, abs=1e-3)
    cd = computed(ACETONE_SCALED_S0 + [(A + "FREQ_ES1.log", ["freq_es"])])
    s1 = states(cd)["S1"]
    assert s1.adiabatic == pytest.approx(3.964, abs=1e-3)
    assert s1.zero_zero is None and s1.zero_zero_scale_factors is None
    assert s1.reasons["zero_zero"] == ("the zero-point energies were computed with different frequency scale factors (0.97 for "
                                       "the ground state, 1 for S1)")
    assert "S1, 0-0 energy: the zero-point energies were computed with different frequency scale factors" in table(cd)
    assert export_json.results(cd)["relaxed_excited_states"]["states"][0]["zero_zero_eV"] is None


@pytest.mark.parametrize("ground", [[(A + "FREQ_scaled097.log", ["freq"]), (A + "FREQ.log", ["freq"])],
                                    [(A + "FREQ.log", ["freq"]), (A + "FREQ_scaled097.log", ["freq"])]])
def test_0_0_energy_does_not_depend_on_the_order_of_the_logs(ground):
    """Codex audit of 20/12/2026, finding B1 (decisions D2 and D3, docs/decisions/2026-12-20-reference-roles.md): with both
    ground-state frequency logs, scaled by 0.97 and unscaled, the first one in the YAML file was taken. FREQ_scaled097 first
    gave no 0-0 energy (its factor differs from that of FREQ_ES1), FREQ first gave 3.905 eV. The zero-point energy of the
    ground state is now the one with the factor of the excited state: 3.905 eV in both orders, the difference of the sums E +
    ZPE printed by Gaussian."""
    pattern = r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)"
    cd = computed([(A + "OPT.log", ["opt"])] + ground + [(A + "OPT_ES1.log", ["opt_es"]), (A + "FREQ_ES1.log", ["freq_es"])])
    s1 = states(cd)["S1"]
    assert s1.zero_zero == pytest.approx((last(pattern, A + "FREQ_ES1.log") - last(pattern, A + "FREQ.log")) * EV, abs=2e-4)
    assert s1.zero_zero == pytest.approx(3.905, abs=1e-3) and s1.zero_zero_scale_factors == (1.0, 1.0)


def test_ground_state_zero_point_energies_that_disagree():
    """Decision D2: two ground-state logs whose zero-point energies differ by more than 1e-6 hartree (ORCA 7.0 acetone,
    OPT_FREQ.out and FREQ.out, same geometry: 4.06e-6 hartree, printed in the logs) are not interchangeable. The flagged one
    is used with a note; when neither is flagged, no zero-point energy is chosen, with the spread and the files."""
    from quchemreport.data_enrichment import relaxed_states as rs
    o = "orca7/acetone/"
    zpe = r"Zero point energy\s+\.\.\.\s+(-?\d+\.\d+) Eh"
    spread = abs(last(zpe, o + "OPT_FREQ.out") - last(zpe, o + "FREQ.out"))
    assert spread == pytest.approx(4.06e-6, abs=2e-8)
    cd = computed([(o + "OPT_FREQ.out", ["opt", "freq"]), (o + "FREQ.out", ["freq"]), (o + "TD.out", ["td"])])
    indexes = list(range(len(cd.metadata.log_files)))
    minima, reason = rs._ground_state_minima(cd, cd.comp_details.general.solvent[0])
    assert reason is None and [cd.metadata.log_files[i] for i in minima] == ["OPT_FREQ.out", "FREQ.out"]
    flagged, reason = rs._ground_state_zpe(cd, indexes, minima, 1.0, "S1")      # OPT_FREQ.out is the reference
    assert reason is None and cd.metadata.log_files[flagged] == "OPT_FREQ.out"
    cd.metadata.ref_log_file_idx = 2       # a reference that has no frequencies: neither of the two is flagged
    neither, reason = rs._ground_state_zpe(cd, indexes, minima, 1.0, "S1")
    assert neither is None
    assert reason.startswith("the zero-point energy of the ground state differs by 4.1e-06 hartree (0.11 meV) between "
                             "OPT_FREQ.out, FREQ.out: mark the log to use with reference: true")


def test_0_0_energy_with_unknown_scale_factors():
    """Both factors not printed (ORCA before 4.1): the 0-0 energy is given, the caption says so; one factor not printed: not
    given, the two cannot be checked to be the same."""
    log = A + "FREQ_ES1.log"
    def no_factor(indices):
        def change(cd):
            for i, name in enumerate(cd.metadata.log_files):
                if name in indices:
                    cd.comp_details.freq.thermochemistry_frequency_scale_factor[i] = None
        return change
    both = computed(ACETONE + [(log, ["freq_es"])], change=no_factor({"FREQ.log", "FREQ_ES1.log"}))
    s1 = states(both)["S1"]
    assert s1.zero_zero == pytest.approx(3.905, abs=1e-3) and s1.zero_zero_scale_factors == (None, None)
    assert "energies (frequency scale factors of the programs: S1, not printed for the ground state and not printed for S1)" \
        in table(both)
    one = computed(ACETONE + [(log, ["freq_es"])], change=no_factor({"FREQ_ES1.log"}))
    s1 = states(one)["S1"]
    assert s1.zero_zero is None
    assert s1.reasons["zero_zero"] == ("the frequency scale factor of the zero-point energy of S1 is not printed by the program, "
                                       "that of the ground state is 1")


def test_0_0_energy_of_unscaled_frequencies_states_their_factors():
    cd = computed(ACETONE + [(A + "FREQ_ES1.log", ["freq_es"])])
    assert states(cd)["S1"].zero_zero_scale_factors == (1.0, 1.0)
    assert export_json.results(cd)["relaxed_excited_states"]["states"][0]["zero_zero_frequency_scale_factors"] == [1.0, 1.0]
    assert "harmonic zero-point energies (not scaled)" in table(cd)


def test_0_0_energy_is_the_difference_of_the_sums_of_gaussian():
    """The formula only, on h2co with the sign of the imaginary frequency changed: Gaussian's own sums E + ZPE."""
    def change(cd):
        cd.results.freq.vibrational_freq = [None if f is None else [abs(x) for x in f] for f in cd.results.freq.vibrational_freq]
    pattern = r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)"
    s1 = states(computed(H2CO, change))["S1"]
    # sums printed with 6 decimals in hartree
    assert s1.zero_zero == pytest.approx((last(pattern, H + "FREQ_ES1.log") - last(pattern, H + "FREQ.log")) * EV, abs=2e-4)


def test_frequencies_at_another_geometry_are_not_combined(caplog):
    """The second bullet of finding F-SCI-8: a freq_es log was never compared with its opt_es log."""
    def change(cd):
        cd.results.freq.vibrational_freq = [None if f is None else [abs(x) for x in f] for f in cd.results.freq.vibrational_freq]
        cd.results.geometry.nuclear_repulsion_energy_from_xyz[-1] *= 1.001
    cd = computed(H2CO, change)
    found = cd.derived.optimized_excited_states.relaxed_states
    assert [s.log_file for s in found] == ["OPT_ES1.log", "FREQ_ES1.log"]
    assert found[0].zero_zero is None and found[0].reasons["zero_zero"] == "no frequencies of S1 at this geometry"
    assert any("FREQ_ES1.log and OPT_ES1.log describe S1 at two geometries" in r.getMessage() for r in caplog.records)


def test_tda_and_full_tddft_are_not_mixed():
    d = "gaussian/o2/"
    cd = computed([(d + "OPT.log", ["opt"]), (d + "TD.log", ["td"]), (d + "OPT_ES1_TDA.log", ["opt_es"])])
    (state,) = cd.derived.optimized_excited_states.relaxed_states
    assert state.adiabatic is not None and state.vertical_absorption is None and state.stokes_shift is None
    assert state.reasons["vertical_absorption"] == "TD.log is a TD-DFT calculation, the optimization is TDA"


def test_no_adiabatic_energy_without_an_optimized_ground_state():
    """The ground state computed by a single point only. The optimization OPT.log stands for it, typed sp: the reading
    refuses that type since 20/12/2026 (scanlog.step_types), so the type is forced."""
    cd = computed([(H + "OPT.log", ["sp"]), (H + "TD.log", ["td"]), (H + "OPT_ES1.log", ["opt_es"])], forced_types=True)
    s1 = states(cd)["S1"]
    assert s1.adiabatic is None and "no optimization of the ground state" in s1.reasons["adiabatic"]
    assert s1.stokes_shift is not None
    assert "S1, adiabatic energy and 0-0 energy: no optimization of the ground state" in table(cd)


def test_other_medium_is_not_mixed():
    def change(cd):
        cd.comp_details.general.solvent[-1] = "water (SMD-IEFPCM)"
    s1 = states(computed([(H + "OPT.log", ["opt"]), (H + "TD.log", ["td"]), (H + "OPT_ES1.log", ["opt_es"])], change))["S1"]
    assert s1.adiabatic is None and s1.vertical_absorption is None and s1.stokes_shift is None
    assert s1.reasons["adiabatic"] == "no optimization of the ground state in the medium of this state (water (SMD-IEFPCM))"


def test_no_adiabatic_energy_from_a_ground_state_that_is_not_a_minimum():
    """Codex audit of 20/12/2026, finding A6, decision D1 (docs/decisions/2026-12-20-reference-roles.md): an optimization
    that did not converge, or a ground state with an imaginary frequency, is not the zero of an adiabatic energy (a
    difference between minima). Until then the adiabatic energy of h2co S1 was given (3.797 eV here), with only a separate
    warning on the log. The values are changed in the parsed data (no such log in tests/data)."""
    logs = H2CO[:3] + [(H + "OPT_ES1.log", ["opt_es"])]
    assert states(computed(logs))["S1"].adiabatic is not None

    def unconverged(cd):
        cd.results.geometry.OPT_DONE[0] = False
    s1 = states(computed(logs, unconverged))["S1"]
    assert s1.adiabatic is None and s1.zero_zero is None
    assert s1.reasons["adiabatic"] == "the optimization of the ground state did not converge (OPT.log)"

    def saddle(cd):
        cd.results.freq.vibrational_freq[1] = [-250.0] + list(cd.results.freq.vibrational_freq[1][1:])
    s1 = states(computed(logs, saddle))["S1"]
    assert s1.adiabatic is None
    assert s1.reasons["adiabatic"] == ("the ground state has an imaginary frequency (250i cm-1): its geometry is not a "
                                       "minimum")


def test_energy_zero_is_an_optimization():
    """Decision D1: the energy zero is an optimization of the ground state, not a frequency job at the same point.
    ORCA 7.0 acetone, OPT_FREQ.out and FREQ.out (the same geometry) print SCF energies 5.06e-5 hartree (1.38 meV)
    apart (final COSX integration under other SCF settings, studies/2026-12-20-reference-tolerance): the zero is
    OPT_FREQ.out, whichever log is the reference, without a disagreement."""
    o = "orca7/acetone/"
    spread = abs(final_energy(o + "OPT_FREQ.out") - final_energy(o + "FREQ.out"))
    assert spread == pytest.approx(5.057e-5, abs=1e-8)
    adiabatic = (final_energy(o + "OPT_ES1.out") - final_energy(o + "OPT_FREQ.out")) * EV                # 4.019 eV
    for logs in ([(o + "OPT_FREQ.out", ["opt", "freq"]), (o + "FREQ.out", ["freq"])],
                 [(o + "FREQ.out", ["freq"]), (o + "OPT_FREQ.out", ["opt", "freq"])]):
        s1 = states(computed(logs + [(o + "TD.out", ["td"]), (o + "OPT_ES1.out", ["opt_es"])]))["S1"]
        assert s1.adiabatic == pytest.approx(adiabatic, abs=1e-5) and s1.ground_state_log_file == "OPT_FREQ.out"


def test_ground_state_optimizations_that_disagree(caplog):
    """Decision D2: two optimizations of the ground state whose SCF energies differ by more than 1e-6 hartree. ORCA 7.0
    acetone OPT_FREQ.out and OPT_FREQ_noMO.out print the same energy; the second one is moved here by 5.06e-5 hartree
    in the parsed data, the difference of two ORCA jobs with other SCF settings (no pair of optimizations of tests/data
    differs this way). The flagged one is the zero, with a note; neither flagged: no adiabatic energy, the reason naming
    both."""
    from quchemreport.data_enrichment import reference_roles
    o = "orca7/acetone/"
    assert final_energy(o + "OPT_FREQ.out") == final_energy(o + "OPT_FREQ_noMO.out")

    def apart(cd):
        cd.results.wavefunction.total_molecular_energy[1] += 5.057e-5
    cd = computed([(o + "OPT_FREQ.out", ["opt", "freq"]), (o + "OPT_FREQ_noMO.out", ["opt", "freq"]),
                   (o + "TD.out", ["td"]), (o + "OPT_ES1.out", ["opt_es"])], apart)
    indexes = list(range(len(cd.metadata.log_files)))
    s1 = states(cd)["S1"]                  # the first log is flagged (computed)
    assert s1.adiabatic == pytest.approx((final_energy(o + "OPT_ES1.out") - final_energy(o + "OPT_FREQ.out")) * EV, abs=1e-5)
    assert any("SCF energy of the ground state differs by 5.1e-05 hartree (1.38 meV) between OPT_FREQ.out, "
               "OPT_FREQ_noMO.out; OPT_FREQ.out (reference: true) is used" in r.getMessage() for r in caplog.records)
    # the same logs with the reference chosen by quchemreport (no reference: true, decision D4): not a choice of the user
    cd.metadata.reference_automatic = True
    zero, reason = reference_roles.energy_zero(cd, indexes, cd.metadata.log_files.index("OPT_ES1.out"))
    assert zero is None
    assert reason == ("the SCF energy of the ground state differs by 5.1e-05 hartree (1.38 meV) between OPT_FREQ.out, "
                      "OPT_FREQ_noMO.out: mark the log to use with reference: true")


def test_frequency_step_is_not_the_energy_zero():
    """Decision D1 (Codex review of aad557c, finding B3): a step that is not an optimization (cclib optdone not true)
    is not the energy zero. ORCA 7 acetone FREQ.out (a frequency job, optdone not set) declared [opt, freq] and
    listed first: the zero is OPT_FREQ.out, 4.018975 eV, not the 4.020352 eV of FREQ.out (5.06e-5 hartree apart, SCF
    settings). Since 20/12/2026 the reading refuses that declaration (scanlog.step_types; test_step_types
    test_frequency_job_declared_as_an_optimization_stops) and gives the Freq step of a Gaussian opt freq job the type
    freq alone; the guard of role E is kept, tested here with the types forced."""
    o = "orca7/acetone/"
    cd = computed([(o + "FREQ.out", ["opt", "freq"]), (o + "OPT_FREQ.out", ["opt", "freq"]), (o + "TD.out", ["td"]),
                   (o + "OPT_ES1.out", ["opt_es"])], forced_types=True)
    s1 = states(cd)["S1"]
    assert s1.ground_state_log_file == "OPT_FREQ.out"
    assert s1.adiabatic == pytest.approx((final_energy(o + "OPT_ES1.out") - final_energy(o + "OPT_FREQ.out")) * EV, abs=1e-5)


def test_an_unconverged_optimization_is_left_out():
    """Thomas Cauchy, 20/12/2026 (Codex review of aad557c, finding F1): an optimization that did not converge beside a
    converged one is left out, it does not refuse the energy zero. h2co OPT.log (converged) and OPT_noMO.log (the same
    optimization without orbitals) marked unconverged in the parsed data (no such pair in tests/data)."""
    def failed(cd):
        cd.results.geometry.OPT_DONE[cd.metadata.log_files.index("OPT_noMO.log")] = False
    logs = H2CO[:3] + [(H + "OPT_noMO.log", ["opt"]), (H + "OPT_ES1.log", ["opt_es"])]
    s1 = states(computed(logs, failed))["S1"]
    assert s1.ground_state_log_file == "OPT.log"
    assert s1.adiabatic == pytest.approx((e_td(H + "OPT_ES1.log") - scf(H + "OPT.log")) * EV, abs=2e-4)      # 3.797


def test_a_transition_state_is_not_the_energy_zero():
    """Decision D1, on a real saddle point: hcn_ts OPT_FREQ.log (one imaginary frequency, 1157i cm-1 printed in the log)
    is not the zero of an adiabatic energy (no excited state of HCN in tests/data: the role is asked directly)."""
    from quchemreport.data_enrichment import reference_roles
    cd = computed([("gaussian/hcn_ts/OPT_FREQ.log", ["opt", "freq"])])
    assert "1157" in text("gaussian/hcn_ts/OPT_FREQ.log")
    zero, reason = reference_roles.energy_zero(cd, [0] * len(cd.metadata.log_files), 0)
    assert zero is None
    assert reason == "the ground state has an imaginary frequency (1157i cm-1): its geometry is not a minimum"


NIST_A = 2.02613e18       # A (s-1) = 2.02613e18 S / lambda^3, line strength S in atomic units, lambda in angstrom


def test_fluorescence_rate_from_the_transition_dipole():
    """Independent formula (Einstein coefficient from the line strength, as in the NIST tables), with the dipole strength
    "Dip. S." that Gaussian prints beside f: camphor S1, f = 0.0014. Within the rounding of f (4 decimals: 3.6 %)."""
    log = "gaussian/camphor/OPT_ES1.log"
    cd = computed([("gaussian/camphor/OPT.log", ["opt", "freq"]), ("gaussian/camphor/TD.log", ["td"]), (log, ["opt_es"])])
    s1 = states(cd)["S1"]
    block = text(log).split("Ground to excited state transition electric dipole moments (Au):")[-1]
    dipole_strength = float(block.splitlines()[2].split()[4])
    wavelength = 12398.4198 / excitation(log)
    assert s1.k_r == pytest.approx(NIST_A * dipole_strength / wavelength ** 3, rel=0.04)
    assert s1.k_r == pytest.approx(5.5e5, rel=0.01) and s1.lifetime == pytest.approx(1 / s1.k_r)


def test_no_fluorescence_rate_for_a_triplet_or_a_zero_oscillator_strength():
    cd = computed(ACETONE)
    assert states(cd)["T1"].k_r is None and "k_r" not in states(cd)["T1"].reasons
    s1 = states(computed(H2CO))["S1"]               # n -> pi* of planar formaldehyde: f = 0 by symmetry
    assert s1.k_r is None and s1.lifetime is None and "printed as zero" in s1.reasons["k_r"]


def test_table_and_json():
    cd = computed(ACETONE)
    tex = table(cd)
    row = next(line for line in tex.splitlines() if line.startswith("S1&"))
    assert row.startswith("S1&4.456 (278 nm)&3.964&--&3.122 (397 nm)&1.334 (107")
    assert r"3.0 $\times$ 10$^{5}$&3.4 $\mu$s" in row
    assert "Adiabatic S1-T1 energy difference: 0.776 eV" in tex
    assert "S1, 0-0 energy: no frequencies of S1 at this geometry" in tex
    data = export_json.results(cd)["relaxed_excited_states"]
    assert data["adiabatic_s1_t1_gap_eV"] == pytest.approx(0.776, abs=1e-3)
    assert [s["state"] for s in data["states"]] == ["S1", "T1"] and data["states"][0]["zero_zero_eV"] is None


# Implicit solvent (part D of F-SCI-6): the regime of each energy is printed by the program

B = "gaussian/butadiene_water/"
BUTADIENE = [(B + "OPT.log", ["opt"]), (B + "TD.log", ["td"]), (B + "OPT_ES1.log", ["opt_es"])]


def test_optimization_in_a_solvent_gives_the_emission_in_equilibrium():
    """Butadiene in water: the Stokes shift of the two usual logs would subtract two regimes, 0.41 eV too large."""
    s1 = states(computed(BUTADIENE))["S1"]
    assert "Using equilibrium solvation" in text(B + "OPT_ES1.log") and "Using non-equilibrium" in text(B + "TD.log")
    assert (s1.absorption_regime, s1.emission_regime) == ("non-equilibrium", "equilibrium")
    assert s1.adiabatic == pytest.approx((e_td(B + "OPT_ES1.log") - scf(B + "OPT.log")) * EV, abs=2e-4)
    assert s1.stokes_shift is None and "type td_es" in s1.reasons["stokes_shift"]


def test_single_point_out_of_equilibrium_gives_the_emission():
    cd = computed(BUTADIENE + [(B + "TD_ES1.log", ["td_es"])])
    (s1,) = cd.derived.optimized_excited_states.relaxed_states
    assert s1.vertical_emission == pytest.approx(excitation(B + "TD_ES1.log"), abs=1e-4)                  # 5.086, not 4.678
    assert s1.emission_log_file == "TD_ES1.log" and s1.log_file == "OPT_ES1.log"
    assert s1.stokes_shift == pytest.approx(excitation(B + "TD.log") - excitation(B + "TD_ES1.log"), abs=2e-4)
    assert s1.adiabatic == pytest.approx((e_td(B + "OPT_ES1.log") - scf(B + "OPT.log")) * EV, abs=2e-4)   # in equilibrium
    tex = table(cd)
    assert "vertical absorption in non-equilibrium, vertical emission in non-equilibrium" in tex
    data = export_json.results(cd)["relaxed_excited_states"]["states"][0]
    assert data["vertical_emission_solvent"] == "non-equilibrium" and data["solvent_model"] == "linear response"


def test_absorption_in_the_regime_of_the_emission():
    """Two TD logs at the ground-state geometry: the one in the regime of the emission is used."""
    s1 = states(computed([BUTADIENE[0], BUTADIENE[1], (B + "TD_eq.log", ["td"]), BUTADIENE[2]]))["S1"]
    assert s1.absorption_log_file == "TD_eq.log" and s1.absorption_regime == s1.emission_regime == "equilibrium"
    assert s1.stokes_shift == pytest.approx(excitation(B + "TD_eq.log") - excitation(B + "OPT_ES1.log"), abs=2e-4)


G = "gaussian/butadiene_gas/"
BUTADIENE_GAS = [(G + "OPT.log", ["opt"]), (G + "TD.log", ["td"]), (G + "OPT_ES1.log", ["opt_es"])]


@pytest.mark.parametrize("reference", ["gas", "water"])
def test_each_medium_has_the_energy_zero_of_its_medium(reference):
    """Decision D5 (docs/decisions/2026-12-20-reference-roles.md): with quality_control.checks solvent and
    nuclear_repulsion off (the optimized geometries of the two media differ), the energy zero of an optimized excited state
    is the ground-state optimization in its medium (role E), whichever log is the reference. Butadiene in the gas phase
    (gaussian/butadiene_gas, Slurm job 65654) and in water (PCM), same inputs otherwise. Until 20/12/2026 the zero was
    the reference: the S1 of the other medium had no adiabatic energy ("the reference is in another medium"). Expected
    values: the energies printed in the logs."""
    gas, water = (BUTADIENE_GAS, BUTADIENE) if reference == "gas" else (BUTADIENE, BUTADIENE_GAS)
    in_gas, in_water = sorted(computed(gas + water).derived.optimized_excited_states.relaxed_states,
                              key=lambda s: not s.solvent.endswith("(gas phase)"))
    assert in_gas.solvent == "none (gas phase)" and in_water.solvent.startswith("water")
    assert in_gas.adiabatic == pytest.approx((e_td(G + "OPT_ES1.log") - scf(G + "OPT.log")) * EV, abs=2e-4)     # 5.742
    assert in_water.adiabatic == pytest.approx((e_td(B + "OPT_ES1.log") - scf(B + "OPT.log")) * EV, abs=2e-4)   # 5.125
    assert in_gas.reasons.get("adiabatic") is None and in_water.reasons.get("adiabatic") is None


def test_energy_zero_with_the_basis_functions_of_the_excited_state():
    """Codex review of 71405f4, finding B2: the basis set of the zero is compared as check_theory compares it, by the
    number of basis functions when both logs give it. Gaussian 6-31G(2df) with 6D/7F (gaussian/mixed/OPT_6D7F.log, 60
    functions) and 5D/10F (SP_5D10F.log, a TD job, 62 functions) have the same name; the first version compared the
    name only and took the 6D/7F optimization as the zero of the 5D/10F calculation. Without the numbers, the names
    are compared in lower case (values changed in the parsed data)."""
    from quchemreport.data_enrichment import reference_roles
    m = "gaussian/mixed/"
    cd = computed([(m + "OPT_6D7F.log", ["opt"]), (m + "SP_5D10F.log", ["td"])])
    assert cd.comp_details.general.basis_set_size[:2] == [60, 62]
    assert reference_roles.energy_zero(cd, [0, 1], 1) == (None, "no optimization of the ground state at the level of "
                                                              "this state (PBE1PBE/6-31G(2df), 62 basis functions)")
    general = cd.comp_details.general
    general.basis_set_size[:2] = [None, None]
    general.basis_set_name[1] = general.basis_set_name[0].lower()
    assert reference_roles.energy_zero(cd, [0, 1], 1) == (0, None)


def test_energy_zero_with_the_charge_of_the_excited_state():
    """Codex review of 71405f4, finding B4: with checks.charge or checks.multiplicity off, an excited state of another
    charge or multiplicity than the ground-state optimizations has no zero (the difference would not be an excitation
    energy of one system). Butadiene in two media, the gas-phase S1 given charge +1 and multiplicity 2 in the parsed
    data (no such log in tests/data)."""
    def cation(cd):
        last = len(cd.metadata.log_files) - 1
        cd.molecule.charges[last], cd.molecule.multiplicity[last] = 1, 2
    rows = computed(BUTADIENE + BUTADIENE_GAS, cation).derived.optimized_excited_states.relaxed_states
    in_gas = next(s for s in rows if s.solvent == "none (gas phase)")
    assert in_gas.adiabatic is None
    assert in_gas.reasons["adiabatic"] == ("no optimization of the ground state with the charge and multiplicity of this "
                                           "state (charge 1, multiplicity 2)")


def test_table_of_two_media():
    """Codex review of 20/12/2026 (finding B1 of the review of role E): with an optimized excited state in the gas phase
    and one in water (decision D5), the PDF table failed (KeyError: no solvation scheme for the gas-phase row). The
    Solvent column now names the medium of each row, and so do the reasons of the missing values."""
    tex = table(computed(BUTADIENE + BUTADIENE_GAS))
    rows = [line for line in tex.splitlines() if line.startswith("S1&")]
    assert [row.split("&")[1] for row in rows] == ["water, LR", "gas phase"]
    assert "S1 (water, LR), 0-0 energy: no frequencies of the ground state" in tex
    assert "S1 (gas phase), 0-0 energy: no frequencies of the ground state" in tex


def test_energy_zero_at_the_level_of_the_excited_state():
    """Decision D1 (Codex review of aad557c, finding B2): the energy zero has the level of theory of the excited state.
    With quality_control.checks theory off, a Hartree-Fock optimization of butadiene in the gas phase
    (gaussian/butadiene/HF_OPT.log, -154.919654 hartree) beside the PBE0 S1 optimized in the gas phase gave an adiabatic
    energy of -17.908 eV; it is refused, and the PBE0 optimization is used when it is given (5.742 eV)."""
    hf = ("gaussian/butadiene/HF_OPT.log", ["opt"])
    rows = computed(BUTADIENE + [hf] + BUTADIENE_GAS[1:]).derived.optimized_excited_states.relaxed_states
    in_gas = next(s for s in rows if s.solvent == "none (gas phase)")
    assert in_gas.adiabatic is None
    assert in_gas.reasons["adiabatic"] == ("no optimization of the ground state at the level of this state "
                                           "(PBE1PBE/6-31G(d), 72 basis functions)")  # 72: OPT_ES1.log
    rows = computed(BUTADIENE + [hf] + BUTADIENE_GAS).derived.optimized_excited_states.relaxed_states
    in_gas = next(s for s in rows if s.solvent == "none (gas phase)")
    assert in_gas.adiabatic == pytest.approx((e_td(G + "OPT_ES1.log") - scf(G + "OPT.log")) * EV, abs=2e-4)     # 5.742


def test_orca_prints_the_regime_too():
    d = "orca7/butadiene_water/"
    logs = [(d + "OPT.out", ["opt"]), (d + "TD.out", ["td"]), (d + "OPT_ES1.out", ["opt_es"])]
    assert states(computed(logs))["S1"].stokes_shift is None
    s1 = states(computed(logs + [(d + "TD_ES1.out", ["td_es"])]))["S1"]
    state = r"STATE\s+1:\s+E=\s+\d+\.\d+ au\s+(\d+\.\d+) eV"
    assert s1.vertical_emission == pytest.approx(last(state, d + "TD_ES1.out"), abs=1e-3)
    assert s1.stokes_shift == pytest.approx(last(state, d + "TD.out") - last(state, d + "TD_ES1.out"), abs=2e-3)


E_AC = "gaussian/acetaldehyde_ethanol/"
ACETALDEHYDE = [(E_AC + "OPT_FREQ.log", ["opt", "freq"]), (E_AC + "TD.log", ["td"]), (E_AC + "OPT_FREQ_ES1.log", ["opt_es", "freq_es"]),
                (E_AC + "TD_ES1.log", ["td_es"])]


def test_gaussian_documentation_example_linear_response():
    """Values published by Gaussian, Inc. (gaussian.com/scrf, fluorescence of acetaldehyde, B3LYP/6-31+G(d,p), ethanol)."""
    s1 = states(computed(ACETALDEHYDE))["S1"]
    assert s1.vertical_absorption == pytest.approx(4.3767, abs=1e-4)
    assert s1.adiabatic == pytest.approx((-153.705917055 + 153.851763001) * EV, abs=2e-4)
    pattern = r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)"
    assert s1.zero_zero == pytest.approx((last(pattern, E_AC + "OPT_FREQ_ES1.log") - last(pattern, E_AC + "OPT_FREQ.log")) * EV, abs=2e-4)


def test_spectra_and_density_differences_are_not_computed_twice():
    from quchemreport.data_enrichment.optimized_excited_states import redundant_logs
    cd = computed(BUTADIENE + [(B + "TD_ES1.log", ["td_es"])])
    assert redundant_logs(cd, [([2, 3], "S1")]) == ({2}, {3})          # spectra of TD_ES1, density difference of OPT_ES1
    assert redundant_logs(cd, [([2], "S1")]) == (set(), set())         # without td_es, nothing is left out


def test_td_es_needs_the_number_of_its_state(tmp_path):
    from pydantic import ValidationError
    from quchemreport.config.config import LogFile
    log = tmp_path / "a.log"
    log.write_text("")
    assert LogFile(path=log, type="td_es", excited_state_number=1).type == ["td_es"]
    with pytest.raises(ValidationError, match="excited_state_number must be set"):
        LogFile(path=log, type="td_es")


def test_nothing_without_an_optimized_excited_state():
    cd = computed([(H + "OPT.log", ["opt"]), (H + "TD.log", ["td"])])
    assert cd.derived.optimized_excited_states.relaxed_states == []
    assert not render_relaxed_states(Section("x"), cd) and export_json.results(cd)["relaxed_excited_states"] is None


# State-specific schemes of Gaussian (step 2 of part D): the solvent responds to the density of the state

CLR = [(E_AC + "TD_cLR.log", ["td"]), (E_AC + "TD_ES1_cLR.log", ["td_es"]), (E_AC + "SP_ES1_cLR.log", ["sp_es"])]
EI = [(E_AC + "TD_EI.log", ["td"]), (E_AC + "TD_ES1_EI.log", ["td_es"]), (E_AC + "SP_ES1_EI.log", ["sp_es"])]
CORRECTED = r"Total energy after correction\s+=\s+(-?\d+\.\d+)"
ITERATED = r"SC-PCM: The total energy including the PCM contribution is\s+(-?\d+\.\d+)"


def rows(cd):
    return {s.solvent_model: s for s in cd.derived.optimized_excited_states.relaxed_states}


def test_gaussian_documentation_example_corrected_linear_response():
    """gaussian.com/scrf: cLR absorption 4.3603 eV, emission 3.09 eV. One row per scheme, the linear response unchanged."""
    cd = computed(ACETALDEHYDE + CLR)
    lr, clr = rows(cd)["linear response"], rows(cd)["cLR"]
    assert lr.vertical_absorption == pytest.approx(4.3767, abs=1e-4) and lr.emission_log_file == "TD_ES1.log"
    ground = scf(E_AC + "OPT_FREQ.log")
    assert clr.vertical_absorption == pytest.approx((last(CORRECTED, E_AC + "TD_cLR.log") - ground) * EV, abs=1e-6)
    assert clr.vertical_absorption == pytest.approx(4.3603, abs=2e-4)
    assert clr.adiabatic == pytest.approx((last(CORRECTED, E_AC + "TD_ES1_cLR.log") - ground) * EV, abs=1e-6)
    emission = (last(CORRECTED, E_AC + "TD_ES1_cLR.log") - scf(E_AC + "SP_ES1_cLR.log")) * EV
    assert clr.vertical_emission == pytest.approx(emission, abs=1e-6) and clr.vertical_emission == pytest.approx(3.09, abs=0.01)
    assert clr.emission_log_file == "SP_ES1_cLR.log" and clr.emission_regime == "non-equilibrium"
    assert clr.stokes_shift == pytest.approx(clr.vertical_absorption - clr.vertical_emission)
    assert clr.zero_zero - clr.adiabatic == pytest.approx(lr.zero_zero - lr.adiabatic)      # same frequencies
    assert clr.k_r is None and not clr.reasons                # f is that of the linear response: no rate, and nothing missing
    assert cd.derived.optimized_excited_states.s1_t1_gap is None


def test_gaussian_documentation_example_external_iteration():
    """gaussian.com/scrf: external iteration, absorption 4.47 eV, emission 3.13 eV. The excitation energies of these logs are
    those of the last cycle, in the field of one state: not an absorption spectrum, not the energy of the optimized state."""
    cd = computed(ACETALDEHYDE + EI)
    ei = rows(cd)["external iteration"]
    ground = scf(E_AC + "OPT_FREQ.log")
    assert ei.vertical_absorption == pytest.approx((last(ITERATED, E_AC + "TD_EI.log") - ground) * EV, abs=1e-6)
    assert ei.vertical_absorption == pytest.approx(4.47, abs=0.01)
    emission = (last(ITERATED, E_AC + "TD_ES1_EI.log") - scf(E_AC + "SP_ES1_EI.log")) * EV
    assert ei.vertical_emission == pytest.approx(emission, abs=1e-6) and ei.vertical_emission == pytest.approx(3.13, abs=0.01)
    assert ei.adiabatic == pytest.approx((last(ITERATED, E_AC + "TD_ES1_EI.log") - ground) * EV, abs=1e-6)
    names = cd.metadata.log_files
    assert cd.results.wavefunction.optimized_state_energy[names.index("TD_ES1_EI.log")] is None
    lr = rows(cd)["linear response"]
    assert lr.absorption_log_file == "TD.log" and lr.emission_log_file == "TD_ES1.log"


def test_two_frozen_solvents_at_one_geometry_give_no_emission():
    """Both schemes in separate files: nothing says which excited state froze the solvent of each ground state."""
    cd = computed(ACETALDEHYDE + CLR + EI)
    for scheme in ("cLR", "external iteration"):
        row = rows(cd)[scheme]
        assert row.vertical_emission is None and row.stokes_shift is None
        assert "several calculations with a frozen solvent" in row.reasons["vertical_emission"]
        assert row.vertical_absorption is not None and row.adiabatic is not None
    assert rows(cd)["linear response"].vertical_emission == pytest.approx(excitation(E_AC + "TD_ES1.log"), abs=1e-4)
    tex = table(cd)
    assert "S1 (cLR), vertical emission: several calculations" in tex and "S1 (ext. it.), vertical emission" in tex


def test_link1_file_gives_each_step_its_role():
    """TD then SP in one file (types [td_es, sp_es]): the SP is the ground state of the TD step, even when the other scheme
    is there too; the same energies as the two separate files."""
    link = [(E_AC + "LINK1_ES1_cLR.log", ["td_es", "sp_es"])]
    clr = rows(computed(ACETALDEHYDE + CLR[:1] + link))["cLR"]
    separate = rows(computed(ACETALDEHYDE + CLR))["cLR"]
    assert clr.vertical_emission == pytest.approx(separate.vertical_emission, abs=1e-5)         # SCF converged to 1e-8
    assert clr.adiabatic == pytest.approx(separate.adiabatic, abs=1e-6) and clr.emission_log_file == "LINK1_ES1_cLR.log"
    cd = computed(ACETALDEHYDE + CLR[:1] + link + EI)
    assert rows(cd)["cLR"].vertical_emission == pytest.approx(separate.vertical_emission, abs=1e-5)
    assert "several calculations" in rows(cd)["external iteration"].reasons["vertical_emission"]
    lr = rows(cd)["linear response"]
    assert lr.emission_log_file == "TD_ES1.log" and lr.vertical_emission == pytest.approx(excitation(E_AC + "TD_ES1.log"), abs=1e-4)


def test_link1_file_read_from_the_yaml_file():
    """The Link1 file [td_es, sp_es] read as the program reads it: the YAML entries (Config), the types given step by
    step (scanlog.process_logfile_list, step_types), the conformity checks, then the relaxed states; the energies from
    the log text (Codex review of ce581b5, finding F3: no test went through the reading of the types of a multi-step
    file with excited states)."""
    logs = ACETALDEHYDE + CLR[:1] + [(E_AC + "LINK1_ES1_cLR.log", ["td_es", "sp_es"])]
    entries = [{"path": path, "type": types} for path, types in logs]
    for entry in entries:
        if set(entry["type"]) & {"opt_es", "freq_es", "td_es"}:
            entry["excited_state_number"] = 1
    entries[0]["reference"] = True
    config = Config(**report_config(entries))
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        models = process_logfile_list(config, tmp)[1]
        validated = conformity.tests(models, config)
        cd = init_computed_data(len(models))
        cd.metadata.log_files = [m.metadata.log_file for m in models]
        cd.metadata.ref_log_file_idx = validated.ref_log_file_idx
        compute.extract_simple_data(models, models[validated.ref_log_file_idx], cd)
        compute_optimized_state_energies(cd, models, config)
        relaxed_states.compute_relaxed_states(cd, config, [m.metadata.config_idx for m in models])
    assert [(m.metadata.log_file, m.comp_details.general.job_type) for m in models] == [
        ("OPT_FREQ.log (step 1)", ["opt"]), ("OPT_FREQ.log (step 2)", ["freq"]), ("TD.log", ["td"]),
        ("OPT_FREQ_ES1.log (step 1)", ["opt_es"]), ("OPT_FREQ_ES1.log (step 2)", ["freq_es"]), ("TD_ES1.log", ["td_es"]),
        ("TD_cLR.log", ["td"]), ("LINK1_ES1_cLR.log (step 1)", ["td_es"]), ("LINK1_ES1_cLR.log (step 2)", ["sp_es"])]
    link, ground = E_AC + "LINK1_ES1_cLR.log", scf(E_AC + "OPT_FREQ.log")
    clr = rows(cd)["cLR"]
    assert clr.adiabatic == pytest.approx((last(CORRECTED, link) - ground) * EV, abs=1e-6)
    # the last SCF of the file is that of step 2, the ground state in the solvent frozen by S1
    assert clr.vertical_emission == pytest.approx((last(CORRECTED, link) - scf(link)) * EV, abs=1e-6)
    assert clr.emission_log_file == "LINK1_ES1_cLR.log (step 2)" and clr.emission_regime == "non-equilibrium"
    lr = rows(cd)["linear response"]
    assert lr.vertical_emission == pytest.approx(excitation(E_AC + "TD_ES1.log"), abs=1e-4)


def test_ground_state_in_equilibrium_gives_no_emission():
    """NonEq=Load forgotten: the SP is in equilibrium with the ground state, an emission 0.05 eV too high, so none."""
    clr = rows(computed(ACETALDEHYDE + CLR[:1] + [(E_AC + "LINK1_ES1_cLR_noload.log", ["td_es", "sp_es"])]))["cLR"]
    assert clr.vertical_emission is None and "is in equilibrium with the solvent" in clr.reasons["vertical_emission"]
    assert "NonEq=Load (cLR) is missing" in clr.reasons["vertical_emission"]


def test_scheme_without_its_ground_state_and_without_its_absorption():
    clr = rows(computed(ACETALDEHYDE + CLR[1:2]))["cLR"]
    assert clr.adiabatic is not None and clr.vertical_emission is None and clr.vertical_absorption is None
    assert "type sp_es" in clr.reasons["vertical_emission"]
    assert "out of equilibrium at the ground-state geometry (td)" in clr.reasons["vertical_absorption"]
    clr = rows(computed(ACETALDEHYDE + CLR[:1]))["cLR"]
    assert clr.vertical_absorption is not None and "in equilibrium at the geometry of S1 (td_es)" in clr.reasons["adiabatic"]


def test_sp_es_is_a_ground_state_without_state_number(tmp_path):
    from pydantic import ValidationError
    from quchemreport.config.config import LogFile
    log = tmp_path / "a.log"
    log.write_text("")
    assert LogFile(path=log, type="sp_es").excited_state_number is None
    with pytest.raises(ValidationError, match="should only be set"):
        LogFile(path=log, type="sp_es", excited_state_number=1)
    with pytest.raises(ValidationError, match="must be set"):
        LogFile(path=log, type=["td_es", "sp_es"])
    assert LogFile(path=log, type=["td_es", "sp_es"], excited_state_number=1).type == ["td_es", "sp_es"]


def test_no_spectrum_from_the_last_cycle_of_an_external_iteration():
    """TD_EI.log prints the excitations of its last cycle, in the solvent polarized by S1: no absorption spectrum from it."""
    from quchemreport.data_enrichment.compute_flags import ComputeFlags
    from quchemreport.data_enrichment.excited_states import compute_excited_states, compute_velocity_rotatory_strengths
    models = []
    for path in (E_AC + "TD.log", E_AC + "TD_EI.log"):
        for model in read_steps(path):
            model.comp_details.general.job_type, model.metadata.log_file = ["td"], os.path.basename(path)
            models.append(model)
    cd = init_computed_data(len(models))
    cd.metadata.log_files = [m.metadata.log_file for m in models]
    flags = ComputeFlags(compute_ES_transitions_and_EDD=False, compute_ES_NTO=False)
    settings = SimpleNamespace(spectra=SimpleNamespace(range_cm=None), nproc=1)
    with contextlib.redirect_stdout(io.StringIO()):
        compute.extract_simple_data(models, models[0], cd)
        compute_velocity_rotatory_strengths(cd)
        compute_excited_states(cd, models, models[0], None, flags, 0.2, settings)
    spectra = cd.derived.excited_states.absorption_spectrum
    assert spectra[0] is not None and len(spectra[0]) and not spectra[1]
    (status,) = [s for s in cd.derived.section_status if s.section == "absorption_spectrum"]
    assert status.status == "unavailable" and status.log_file == "TD_EI.log" and "external iteration" in status.reason


# Geometry of the calculations at an optimized excited state (conformity.check_excited_state_geometries, 18/12/2026)

def conformity_check(logs, change=None):
    """conformity.check_nuclear_repulsion on the models of logs, a list of (path, types)."""
    from quchemreport.quality_check_engine import conformity
    models = []
    for path, types in logs:
        for model in read_steps(path, "gaussian" if path.startswith("gaussian") else "orca"):
            model.comp_details.general.job_type, model.metadata.log_file = list(types), os.path.basename(path)
            models.append(model)
    if change:
        change(models)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        conformity.check_nuclear_repulsion(conformity.extract_data_models(models))


def test_calculations_at_the_optimized_excited_state_pass():
    LINK = [(E_AC + "LINK1_ES1_cLR.log", ["td_es", "sp_es"])]
    conformity_check(ACETALDEHYDE + CLR + EI + LINK)
    conformity_check(BUTADIENE + [(B + "TD_ES1.log", ["td_es"])])
    d = "orca7/butadiene_water/"
    conformity_check([(d + "OPT.out", ["opt"]), (d + "TD.out", ["td"]), (d + "OPT_ES1.out", ["opt_es"]), (d + "TD_ES1.out", ["td_es"])])


def test_absorption_declared_td_es_stops():
    """Before the check: a row S1 with an emission equal to the absorption (4.377 eV) and a Stokes shift of 0."""
    from quchemreport.quality_check_engine.conformity import ConformityError
    for logs in (ACETALDEHYDE[:3] + [(E_AC + "TD.log", ["td_es"])], ACETALDEHYDE[:2] + [(E_AC + "TD.log", ["td_es"])]):
        with pytest.raises(ConformityError, match="TD.log has the type td_es .* at the geometry of the ground state"):
            conformity_check(logs)
    with pytest.raises(ConformityError, match="OPT_FREQ.log has the type freq_es, opt_es .* geometry of the ground state"):
        conformity_check([(E_AC + "OPT_FREQ.log", ["opt", "freq"]), (E_AC + "OPT_FREQ.log", ["opt_es", "freq_es"])])


def test_single_point_without_its_optimized_excited_state_stops():
    """Before the check: an "adiabatic" energy of 3.969 eV from a single point (TD_ES1_cLR) taken for the optimized state."""
    from quchemreport.quality_check_engine.conformity import ConformityError
    with pytest.raises(ConformityError, match="TD_ES1.log has the type td_es, but it is not at the geometry of an optimized"):
        conformity_check(ACETALDEHYDE[:2] + [(E_AC + "TD_ES1.log", ["td_es"])])
    with pytest.raises(ConformityError, match="TD_ES1_cLR.log has the type td_es, but .*those of the opt_es and freq_es logs: none"):
        conformity_check(ACETALDEHYDE[:2] + CLR)

    def elsewhere(models):           # the ground state of another geometry: nuclear repulsion energy 0.1 % larger
        models[-1].results.geometry.nuclear_repulsion_energy_from_xyz *= 1.001
    with pytest.raises(ConformityError, match="SP_ES1_cLR.log has the type sp_es, but it is not at the geometry"):
        conformity_check(ACETALDEHYDE + [(E_AC + "SP_ES1_cLR.log", ["sp_es"])], change=elsewhere)


def test_mirror_image_of_the_optimized_excited_state_stops():
    """The pyramidal S1 of acetaldehyde is chiral: a TD on its mirror image has the same nuclear repulsion energy and a CPL of
    the opposite sign."""
    from quchemreport.quality_check_engine.conformity import ConformityError

    def mirror(models):
        model = next(m for m in models if m.metadata.log_file == "TD_ES1.log")
        flat = model.results.geometry.elements_3D_coords                 # x1, y1, z1, x2...
        model.results.geometry.elements_3D_coords = [-v if k % 3 == 0 else v for k, v in enumerate(flat)]
    with pytest.raises(ConformityError, match="TD_ES1.log is the mirror image of that of OPT_FREQ_ES1.log"):
        conformity_check(ACETALDEHYDE, change=mirror)


def test_logs_of_the_roles_of_the_reference_are_named():
    """Traceability of the roles (docs/decisions/2026-12-20-reference-roles.md; option (a) of Thomas Cauchy, 20/12/2026): the
    JSON always gives the logs of the ground-state energy and zero-point energy; the PDF names them under the table of the
    log files only when one is not the reference."""
    from quchemreport.report_generator.logfiles import role_sentence
    cd = computed([(A + "OPT.log", ["opt"]), (A + "FREQ.log", ["freq"]), (A + "OPT_ES1.log", ["opt_es"]),
                   (A + "FREQ_ES1.log", ["freq_es"])])
    s1 = export_json.results(cd)["relaxed_excited_states"]["states"][0]
    assert (s1["ground_state_file"], s1["ground_state_zero_point_energy_file"]) == ("OPT.log", "FREQ.log")
    assert role_sentence(cd) == ("Logs used instead of the reference (OPT.log) for the zero-point energy of the ground state "
                                 "(0-0 energies): FREQ.log.")
    assert role_sentence(computed(ACETONE)) == ""


def test_automatic_reference_does_not_settle_a_disagreement():
    """Decision D4: a reference chosen by quchemreport (no reference: true) is not a choice of the user. ORCA 7.0 acetone,
    OPT_FREQ.out and FREQ.out, zero-point energies 4.06e-6 hartree apart: with OPT_FREQ.out marked by the user it is used;
    chosen automatically, no zero-point energy is chosen, with the spread."""
    from quchemreport.data_enrichment import relaxed_states as rs
    o = "orca7/acetone/"
    cd = computed([(o + "OPT_FREQ.out", ["opt", "freq"]), (o + "FREQ.out", ["freq"])])
    indexes = list(range(len(cd.metadata.log_files)))
    minima, _ = rs._ground_state_minima(cd, cd.comp_details.general.solvent[0])
    assert rs._ground_state_zpe(cd, indexes, minima, 1.0, "S1")[0] == 0
    cd.metadata.reference_automatic = True
    zero, reason = rs._ground_state_zpe(cd, indexes, minima, 1.0, "S1")
    assert zero is None and "differs by 4.1e-06 hartree" in reason
