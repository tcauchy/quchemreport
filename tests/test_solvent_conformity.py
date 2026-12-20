"""Conformity check of the medium (quality_control.checks.solvent) and choice of the ion of the
CDFT indices and Fukui functions by medium (data_enrichment.reactivity.ion_single_point), review
point "solvent", 04/12/2026 (docs/decisions/2026-12-04-solvent-consistency.md).

Real logs of formaldehyde at the ground-state optimized geometry: gas phase (OPT / OPT_FREQ,
SPplus = cation, SPminus = anion) and water (Gaussian 09 SMD, ORCA 6.1 CPCM), commit 8d5250f.
Before the check, a gas-phase reference with ions in water went through without a message; with
the cation both in the gas phase and in water, the first one in the YAML file was taken.
"""
import contextlib
import io
import tempfile

import pytest
import yaml

from quchemreport.config.config import Config
from quchemreport.data_enrichment import conceptual_dft, reactivity
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from tests.helpers import report_config, run_report

# program -> (folder, extension, gas-phase reference, solvation suffix, medium of the water logs)
CASES = {
    "gaussian": ("gaussian/h2co", "log", "OPT", "SMD", "water (SMD-IEFPCM, dielectric constant 78.36)"),
    "orca": ("orca6/h2co", "out", "OPT_FREQ", "CPCM", "water (CPCM, dielectric constant 80.15)"),
}
# Ionization energy (eV) all in the gas phase / all in water, from these logs (Slurm job 61647,
# studies/2026-11-28-review/point_solvent/measure_solvent.py)
IONIZATION = {"gaussian": (10.6634, 7.1800), "orca": (10.6998, 7.5062)}
TYPES = {"OPT": ["opt"], "OPT_FREQ": ["opt", "freq"]}   # the others are single points


def config(logfiles=None, solver="gaussian", **checks):
    """Config of example.yaml with the given log files and quality_control.checks values."""
    cfg = report_config(logfiles or [{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True}],
                        solver)
    cfg["quality_control"]["checks"].update(checks)
    return cfg


def models(solver, names):
    """Models of the logs of the formaldehyde folder of the program, read as a report reads
    them (process_logfile_list: job types from the YAML file); the first one is the reference."""
    folder, ext = CASES[solver][:2]
    cfg = config([{"path": f"{folder}/{name}.{ext}", "type": TYPES.get(name, ["sp"]),
                   **({"reference": True} if i == 0 else {})} for i, name in enumerate(names)], solver)
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        return process_logfile_list(Config(**yaml.safe_load(yaml.safe_dump(cfg))), log_storage_path=tmp)[1]


def check(solver, names, enabled):
    """Console output of check_solvent on the logs (the exception goes through)."""
    data = conformity.extract_data_models(models(solver, names))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        conformity.check_solvent(data, enabled)
    return out.getvalue()


@pytest.mark.parametrize("solver", CASES)
def test_the_medium_of_each_log_is_read(solver):
    ref, suffix, water = CASES[solver][2], CASES[solver][3], CASES[solver][4]
    data = conformity.extract_data_models(models(solver, [ref, f"SPplus_{suffix}"]))
    assert data.solvents == ["none (gas phase)", water]


@pytest.mark.parametrize("solver", CASES)
def test_gas_reference_with_ion_in_water_stops(solver):
    ref, suffix = CASES[solver][2], CASES[solver][3]
    with pytest.raises(conformity.ConformityError, match="checks: solvent: false"):
        check(solver, [ref, f"SPplus_{suffix}", "SPminus"], enabled=True)


@pytest.mark.parametrize("solver", CASES)
def test_accepted_mixture_warns_with_the_medium_of_each_log(solver):
    ref, suffix, water = CASES[solver][2], CASES[solver][3], CASES[solver][4]
    out = check(solver, [ref, f"SPplus_{suffix}"], enabled=False)
    assert "Warning: the log files were computed in different media" in out
    assert "none (gas phase)" in out and water in out
    assert f"SPplus_{suffix}" in out


@pytest.mark.parametrize("solver", CASES)
@pytest.mark.parametrize("medium", ["gas", "water"])
def test_one_medium_passes(solver, medium):
    ref, suffix = CASES[solver][2], CASES[solver][3]
    names = [ref, "SPplus", "SPminus"] if medium == "gas" else [f"SP_{suffix}", f"SPplus_{suffix}", f"SPminus_{suffix}"]
    out = check(solver, names, enabled=True)
    assert "Test OK" in out and "Warning:" not in out


def test_the_check_is_on_by_default():
    cfg = config()
    del cfg["quality_control"]["checks"]["solvent"]
    assert Config(**cfg).quality_control.checks.solvent is True


def test_switched_off_check_still_warns():
    # run_selected_tests runs the solvent check whatever its flag: off, it warns
    data = conformity.extract_data_models(models("gaussian", ["OPT", "SPplus_SMD", "SPminus_SMD"]))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        conformity.run_selected_tests(data, Config(**config(solvent=False)))
    assert "Warning: the log files were computed in different media" in out.getvalue()
    with pytest.raises(conformity.ConformityError), contextlib.redirect_stdout(io.StringIO()):
        conformity.run_selected_tests(data, Config(**config(solvent=True)))


def test_command_line_stops_with_status_1():
    report = run_report([{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True},
                         {"path": "gaussian/h2co/SPplus_SMD.log", "type": ["sp"]}])
    assert report.returncode == 1
    assert "different media" in report.output and "SPplus_SMD" in report.output
    assert not [f for f in report.files if f.endswith(".pdf")]


def choose_cation(solver, names):
    """Cation chosen by data_enrichment.reactivity.ion_single_point (the first log is the reference),
    its ionization energy (eV) and the console output."""
    found = models(solver, names)
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        cation = reactivity.ion_single_point(found, [m.molecule.charge for m in found], 1, found[0])
    return cation, conceptual_dft.CDFT_indices(found[0], None, cation).I, out.getvalue()


@pytest.mark.parametrize("solver", CASES)
@pytest.mark.parametrize("water_first", [True, False])
def test_ion_in_the_medium_of_the_reference_whatever_the_yaml_order(solver, water_first):
    # until 04/12/2026 the first cation in the YAML file was taken: I = 7.13 eV (G09) when the
    # cation in water came first
    ref, suffix = CASES[solver][2], CASES[solver][3]
    cations = [f"SPplus_{suffix}", "SPplus"] if water_first else ["SPplus", f"SPplus_{suffix}"]
    cation, ionization, out = choose_cation(solver, [ref] + cations)
    assert cation.comp_details.general.solvent == "none (gas phase)"
    assert ionization == pytest.approx(IONIZATION[solver][0], abs=1e-3)
    assert "(none (gas phase)) is used" in out and "Warning" not in out


@pytest.mark.parametrize("solver", CASES)
def test_ion_only_in_another_medium_is_used_with_a_warning(solver):
    ref, suffix, water = CASES[solver][2], CASES[solver][3], CASES[solver][4]
    cation, _, out = choose_cation(solver, [ref, f"SPplus_{suffix}"])
    assert cation.metadata.log_file.endswith(f"SPplus_{suffix}.{CASES[solver][1]}")
    assert "Warning: the ion of charge 1" in out
    assert f"({water}) than the reference (none (gas phase))" in out


@pytest.mark.parametrize("solver", CASES)
def test_ion_in_water_for_a_reference_in_water(solver):
    suffix, water = CASES[solver][3], CASES[solver][4]
    cation, ionization, out = choose_cation(solver, [f"SP_{suffix}", "SPplus", f"SPplus_{suffix}"])
    assert cation.comp_details.general.solvent == water
    assert ionization == pytest.approx(IONIZATION[solver][1], abs=1e-3)
    assert "Warning" not in out


def reactivity_of(solver, names):
    """Conceptual DFT indices and Fukui status of a report with these logs (the first one is the reference and the model of
    the grids), quality_control.checks.solvent off as the user must set it to combine two media; console output."""
    from types import SimpleNamespace
    from quchemreport.data_enrichment import compute
    from quchemreport.data_enrichment.compute_flags import ComputeFlags
    from quchemreport.utility_services.computed_data import init_computed_data
    from quchemreport.utility_services.parameters import DEFAULT_NPROC
    found = models(solver, names)
    cd = init_computed_data(len(found))
    cd.metadata.log_files = [m.metadata.log_file for m in found]
    cd.metadata.ref_log_file_idx = 0
    flags = ComputeFlags(**{k: False for k in ComputeFlags.__dataclass_fields__})
    flags.compute_CDFT_global_indices = flags.compute_fukui_functions = True
    validated = SimpleNamespace(charge_ref=found[0].molecule.charge, charges=[m.molecule.charge for m in found],
                                ref_log_file_idx=0)
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        compute.extract_simple_data(found, found[0], cd)
        reactivity.compute_reactivity(cd, validated, found[0], found, flags, 0.3, nproc=DEFAULT_NPROC)
    return cd, out.getvalue()


@pytest.mark.parametrize("solver", CASES)
def test_ions_in_water_are_compared_with_the_neutral_molecule_in_water(solver):
    """Role N, option (b) chosen by Thomas Cauchy on 20/12/2026 (docs/decisions/2026-12-20-reference-roles.md): with the
    reference in the gas phase and the ions in water, the neutral molecule in water at the same geometry (SP_SMD, SP_CPCM)
    is the N-electron system of the ions. Until then the reference was: I = 7.129 eV (G09 SMD) and 7.352 eV (ORCA CPCM), the
    water value plus the solvation energy of the neutral molecule (-0.051 and -0.154 eV;
    docs/decisions/2026-12-04-solvent-consistency.md); now
    the ionization energy in water, as with a reference in water (IONIZATION). The Fukui grids, from the orbitals of the
    gas-phase reference, would mix the two media: not computed."""
    ref, suffix = CASES[solver][2], CASES[solver][3]
    cd, out = reactivity_of(solver, [ref, f"SP_{suffix}", f"SPplus_{suffix}", f"SPminus_{suffix}"])
    assert cd.results.wavefunction.I == pytest.approx(IONIZATION[solver][1], abs=1e-3)
    _, ionization_in_water, _ = choose_cation(solver, [f"SP_{suffix}", f"SPplus_{suffix}"])
    assert cd.results.wavefunction.I == pytest.approx(ionization_in_water, abs=1e-9)
    assert "mix the two media" not in out
    assert "Fukui function f+ skipped" in out and "Fukui function f- skipped" in out
    assert cd.derived.reactivity.fukui_functions.f_plus is None and cd.derived.reactivity.fukui_functions.f_minus is None


@pytest.mark.parametrize("solver", CASES)
def test_ions_in_water_without_the_neutral_molecule_in_water_mix_the_media(solver):
    """No neutral molecule in water: the reference, as before 20/12/2026, with the warning (I = 7.129 eV for G09)."""
    ref, suffix = CASES[solver][2], CASES[solver][3]
    cd, out = reactivity_of(solver, [ref, f"SPplus_{suffix}", f"SPminus_{suffix}"])
    mixed = {"gaussian": 7.129, "orca": 7.352}[solver]
    assert cd.results.wavefunction.I == pytest.approx(mixed, abs=1e-3)
    assert "mix the two media" in out


@pytest.mark.parametrize("solver", CASES)
def test_neutral_molecule_of_the_ions_is_named(solver):
    """Traceability of role N: the JSON gives the N-electron system of A and I; the PDF names it when it is not the
    reference (option (a) of Thomas Cauchy, 20/12/2026)."""
    from quchemreport.report_generator import export_json
    from quchemreport.report_generator.logfiles import role_sentence
    ref, suffix, ext = CASES[solver][2], CASES[solver][3], CASES[solver][1]
    cd, _ = reactivity_of(solver, [ref, f"SP_{suffix}", f"SPplus_{suffix}", f"SPminus_{suffix}"])
    neutral = f"SP_{suffix}.{ext}"
    assert export_json.results(cd)["reactivity"]["neutral_file"] == {"electron_affinity": neutral,
                                                                    "ionization_potential": neutral}
    assert (f"for the neutral molecule of the electron affinity: {neutral}; neutral molecule of the ionization energy: "
            f"{neutral}.") in role_sentence(cd)
    cd, _ = reactivity_of(solver, [ref, "SPplus", "SPminus"])
    assert export_json.results(cd)["reactivity"]["neutral_file"]["ionization_potential"] == f"{ref}.{ext}"
    assert role_sentence(cd) == ""
