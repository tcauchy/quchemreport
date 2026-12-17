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
from types import SimpleNamespace

import pytest
from pylatex import Section

from quchemreport.data_enrichment import compute, relaxed_states
from quchemreport.data_enrichment.optimized_excited_states import compute_optimized_state_energies
from quchemreport.report_generator import export_json
from quchemreport.report_generator.optimized_excited_states import render_relaxed_states
from quchemreport.utility_services.computed_data import init_computed_data
from tests.datafiles import DATA
from tests.helpers import read_steps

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


def computed(logs, change=None):
    """ComputedData with the relaxed states of logs, a list of (path, types); the first one is the reference, the
    optimized state is the first of its log. change(computed_data): alter the parsed values before the computation."""
    models = []
    for k, (path, types) in enumerate(logs):
        for model in read_steps(path, "gaussian" if path.startswith("gaussian") else "orca"):
            model.comp_details.general.job_type, model.metadata.config_idx = list(types), k
            model.metadata.log_file = os.path.basename(path)
            models.append(model)
    config = SimpleNamespace(logfiles=[SimpleNamespace(excited_state_number=1 if any("_es" in t for t in types) else None)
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
    cd = computed([(H + "OPT.log", ["sp"]), (H + "TD.log", ["td"]), (H + "OPT_ES1.log", ["opt_es"])])
    s1 = states(cd)["S1"]
    assert s1.adiabatic is None and "no optimization of the ground state" in s1.reasons["adiabatic"]
    assert s1.stokes_shift is not None
    assert "S1, adiabatic energy and 0-0 energy: no optimization of the ground state" in table(cd)


def test_other_medium_is_not_mixed():
    def change(cd):
        cd.comp_details.general.solvent[-1] = "water (SMD-IEFPCM)"
    s1 = states(computed([(H + "OPT.log", ["opt"]), (H + "TD.log", ["td"]), (H + "OPT_ES1.log", ["opt_es"])], change))["S1"]
    assert s1.adiabatic is None and s1.vertical_absorption is None and s1.stokes_shift is None
    assert s1.reasons["adiabatic"] == "the reference is in another medium"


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
