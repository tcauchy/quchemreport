"""The orbitals of the excitation amplitudes of a TD log (data_enrichment.excited_states._td_orbitals): those printed in
the TD log itself, at the geometry of the reference, or none.

The density difference, the transition density, the NTO, d_CT and q_CT of a state change when an orbital changes sign
or when two degenerate orbitals are swapped, and its amplitudes do not; Lambda changes with the shapes of degenerate
orbitals. Strict rule (Thomas Cauchy, 22/12/2026, after three Codex reviews of rules that let a TD without orbitals
borrow those of another log; studies/2026-12-21-orbital-phases): no orbitals in the TD log, no EDD, transition
density, NTO, Lambda, d_CT or q_CT, with the keyword to add.

Logs: tests/data/gaussian/acetone/TD_noread and TD_noread_noMO (the TD of TD.log without guess=read, with and without
orbitals: same SCF energy as OPT, MO 3, 22 and 39 of the opposite sign), orca7/acetone/TD_noMO (TD.out without
Print[ P_MOs ]), gaussian/h2co/TD_noMO (TD.log without pop=full, with guess=read), gaussian/o2 (TD with guess=read and
its orbitals: pi_g orbitals 8 and 9 swapped with respect to OPT).
"""
import contextlib
import io
import os
import tempfile
from types import SimpleNamespace

import numpy as np

from quchemreport.config.config import Config
from quchemreport.data_enrichment import compute
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.data_enrichment.excited_states import compute_excited_states
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from quchemreport.utility_services.computed_data import init_computed_data
from tests.helpers import read_steps, report_config

STEP = 0.3   # bohr: coarse, the same for the two sides of every comparison


def excited(logs, solver="gaussian", change=None):
    """ComputedData of the excited states of logs, a list of (path, type); the first one is the reference and has the
    orbitals of the ground-state pictures (as conformity.select_reference_data with a reference that has them).
    change(models): alter the parsed values first. Also the console output."""
    models = []
    for path, kind in logs:
        for model in read_steps(path, solver):
            model.comp_details.general.job_type, model.metadata.log_file = [kind], os.path.basename(path)
            models.append(model)
    if change:
        change(models)
    config = Config(**report_config([{"path": p, "type": t} for p, t in logs], solver))
    cd = init_computed_data(len(models))
    cd.metadata.log_files = [m.metadata.log_file for m in models]
    cd.metadata.ref_log_file_idx = 0
    flags = ComputeFlags(compute_ES_absorption_spectrum=False, compute_ES_CD_spectrum=False)
    settings = SimpleNamespace(spectra=SimpleNamespace(range_cm=None), nproc=4)
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        compute.extract_simple_data(models, models[0], cd)
        compute_excited_states(cd, models, models[0], config, flags, STEP, settings)
    return cd, out.getvalue()


def validated_and_excited(entries, solver="gaussian", change=None):
    """The report path up to the excited states: the YAML entries read (process_logfile_list), the checks
    (conformity.tests: the reference and the log of the ground-state pictures), then compute_excited_states.
    change(models): alter the parsed values first, or return the models to use. Returns the ComputedData, the models,
    the result of the checks and the console output."""
    config = Config(**report_config(entries, solver))
    out = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        models = process_logfile_list(config, tmp)[1]
        if change:
            models = change(models) or models
        result = conformity.tests(models, config)
        cd = init_computed_data(len(models))
        cd.metadata.log_files = [m.metadata.log_file for m in models]
        cd.metadata.ref_log_file_idx = result.ref_log_file_idx
        flags = ComputeFlags(compute_ES_absorption_spectrum=False, compute_ES_CD_spectrum=False)
        settings = SimpleNamespace(spectra=SimpleNamespace(range_cm=None), nproc=4)
        compute.extract_simple_data(models, models[result.ref_log_file_idx], cd)
        compute_excited_states(cd, models, result.data_for_discretization, config, flags, STEP, settings)
    return cd, models, result, out.getvalue()


def status(cd, section):
    return [(s.status, s.log_file, s.reason) for s in cd.derived.section_status or [] if s.section == section]


def nothing_from_orbitals(cd, i):
    """No density, NTO, Lambda, d_CT or q_CT for log i."""
    es = cd.derived.excited_states
    return (es.ES_densities[i] is None and not es.nto_pairs[i]
            and not any(v is not None for values in (es.Tozer_lambda[i], es.d_ct[i], es.q_ct[i]) for v in values or []))


def without_orbitals(models, i=1):
    """The TD log i as printed without its orbitals (synthetic: its MO coefficients removed after reading)."""
    models[i].results.wavefunction.MO_coefs = []
    models[i].metadata.discretizable = False


def test_gaussian_td_without_orbitals_gets_nothing_from_orbitals():
    """Fails before 22/12/2026: the amplitudes of TD_noread_noMO (real log) were put on the orbitals of OPT, whose MO 3,
    22 and 39 have the opposite sign (transition density of S10 off by 0.30, studies/2026-12-21-orbital-phases)."""
    cd, out = excited([("gaussian/acetone/OPT.log", "opt"), ("gaussian/acetone/TD_noread_noMO.log", "td")])
    assert nothing_from_orbitals(cd, 1)
    (edd,) = status(cd, "excited_states")
    assert edd[:2] == ("unavailable", "TD_noread_noMO.log") and "no orbitals in the TD log" in edd[2]
    assert "add pop=full gfprint to the TD" in edd[2]
    assert status(cd, "nto")[0][:2] == ("unavailable", "TD_noread_noMO.log")
    assert "no EDD, transition density, NTO, Lambda, d_CT or q_CT" in out


def test_gaussian_td_with_its_own_orbitals_uses_them():
    """TD_noread has its orbitals at the geometry of the reference: they are used, whatever its guess."""
    cd, out = excited([("gaussian/acetone/OPT.log", "opt"), ("gaussian/acetone/TD_noread.log", "td")])
    es = cd.derived.excited_states
    assert es.ES_densities[1] is not None and es.nto_pairs[1] and not status(cd, "excited_states")
    assert all(v is not None for v in es.Tozer_lambda[1])
    assert "EDD and NTO from the orbitals of TD_noread.log" in out


def test_gaussian_td_with_guess_read_without_orbitals_gets_nothing_from_orbitals():
    """Fails before 22/12/2026: h2co TD_noMO (real log, guess=read, no orbitals) got the densities of the orbitals of
    OPT. Right there, but guess=read does not prove it (test_gaussian_guess_read_may_swap_degenerate_orbitals)."""
    cd, _ = excited([("gaussian/h2co/OPT.log", "opt"), ("gaussian/h2co/TD_noMO.log", "td")])
    assert nothing_from_orbitals(cd, 1)


def test_gaussian_guess_read_may_swap_degenerate_orbitals():
    """Codex review of 5ac4272..e7f01e4, finding N1, on real logs. gaussian/o2/TD.log read the checkpoint of OPT.log
    (geom=check guess=read): same SCF energy, -150.168410015 hartree after 1 cycle, same geometry; yet its degenerate
    pi_g orbitals 8 and 9 (alpha and beta) are swapped: 2PX of the first O is in MO 9 of OPT.log (line 2097 of the log)
    and in MO 8 of TD.log (line 808). With its orbitals removed (synthetic: a TD without pop=full), it got the densities
    of OPT.log before 22/12/2026: Lambda off by up to 0.32, transition densities by 1.3 to 1.7 (relative norms, Codex
    probe). Now nothing from orbitals; with its own orbitals, everything."""
    o = "gaussian/o2/"
    opt, td = read_steps(o + "OPT.log")[0], read_steps(o + "TD.log")[0]
    assert opt.results.wavefunction.total_molecular_energy == td.results.wavefunction.total_molecular_energy
    for spin in (0, 1):
        a = np.asarray(opt.results.wavefunction.MO_coefs[spin], float)
        b = np.asarray(td.results.wavefunction.MO_coefs[spin], float)
        for k in (7, 8):    # MO 8 and 9, 0-based
            assert abs(a[k] @ b[k]) < 1e-6 and abs(a[k] @ b[15 - k]) > 0.99 * np.linalg.norm(a[k]) * np.linalg.norm(b[15 - k])
    cd, _ = excited([(o + "OPT.log", "opt"), (o + "TD.log", "td")], change=without_orbitals)
    assert nothing_from_orbitals(cd, 1)
    own, _ = excited([(o + "OPT.log", "opt"), (o + "TD.log", "td")])
    assert own.derived.excited_states.ES_densities[1] is not None
    assert all(v is not None for v in own.derived.excited_states.Tozer_lambda[1])


def test_orca_td_without_its_orbitals_gets_nothing_from_orbitals():
    """Fails before 21/12/2026: the amplitudes of orca7/acetone/TD_noMO (real log) were put on the orbitals of OPT_FREQ,
    of which ORCA, redoing the SCF, gives other signs (44 of 86)."""
    o = "orca7/acetone/"
    cd, _ = excited([(o + "OPT_FREQ.out", "opt"), (o + "TD_noMO.out", "td")], "orca")
    assert nothing_from_orbitals(cd, 1)
    (edd,) = status(cd, "excited_states")
    assert edd[0] == "unavailable" and "Print[ P_MOs ] 1" in edd[2]


def test_orbitals_of_other_logs_are_never_used():
    """On the report path (checks included), real logs: h2co OPT_noMO (reference, no orbitals), TD_full (its own
    orbitals; the checks take them for the ground-state pictures) and TD_noMO (no orbitals): TD_full uses its own,
    TD_noMO gets nothing from those of TD_full (Codex review of 5cab15b, finding B1: they were lent to it)."""
    h = "gaussian/h2co/"
    cd, models, result, _ = validated_and_excited([{"path": h + "OPT_noMO.log", "type": "opt", "reference": True},
                                                   {"path": h + "TD_full.log", "type": "td"},
                                                   {"path": h + "TD_noMO.log", "type": "td"}])
    assert result.data_for_discretization is models[1]
    assert cd.derived.excited_states.ES_densities[1] is not None
    assert nothing_from_orbitals(cd, 2)


def test_td_with_its_own_orbitals_without_any_other_log_with_orbitals():
    """Codex review of 5ac4272..e7f01e4, finding N3, on real logs: the first two steps of
    gaussian/h2co/OPT_noMO_TD_EI_SP_LINK1.log (an optimization without orbitals, then a TD with external iteration and
    its own orbitals, at the optimized geometry; the third step, a neutral single point, left out after reading). No log
    has the orbitals of the ground-state pictures (the TD is another state: SCF energy 1.75e-3 hartree above); the TD
    has its own, and they give its densities. Fails before 22/12/2026: nothing ("no log file with MO coefficients for
    the reference")."""
    entry = [{"path": "gaussian/h2co/OPT_noMO_TD_EI_SP_LINK1.log", "type": ["opt", "td", "sp"], "reference": True}]
    cd, _, result, _ = validated_and_excited(entry, change=lambda models: models[:2])
    assert result.data_for_discretization is None
    es = cd.derived.excited_states
    assert es.ES_densities[1] is not None and es.nto_pairs[1]
    full, *_ = validated_and_excited(entry)      # the same TD, its own orbitals, with the single point present
    assert np.allclose(es.Tozer_lambda[1], full.derived.excited_states.Tozer_lambda[1], rtol=0, atol=1e-12)


def test_td_without_orbitals_keeps_the_warnings_on_its_amplitudes():
    """Codex review of 5cab15b, finding F2: an ORCA TD without TDA prints the weights of the excitations, not their
    coefficients; with its orbitals removed (synthetic, orca6/h2co/TD_noTDA), the warning on the weights is still given
    (the table uses it too)."""
    o = "orca6/h2co/"
    cd, _ = excited([(o + "OPT_FREQ.out", "opt"), (o + "TD_noTDA.out", "td")], "orca", change=without_orbitals)
    reasons = [s[2] for s in status(cd, "excited_states")]
    assert any("Print[ P_MOs ] 1" in r for r in reasons)
    assert any("weights of the excitations without their coefficients" in r for r in reasons)
    assert nothing_from_orbitals(cd, 1)


def test_nto_pairs_of_each_td_on_its_own_basis_set():
    """Codex review of 0153917..11df907, finding N4: one NTO reference for every TD, the last TD's, drew the pairs of an
    earlier TD with another basis set. Real logs gaussian/mixed: OPT_6D7F (reference) and two TDs, TD_6D7F (60 basis
    functions) and SP_5D10F (a TD, 62); the geometry of SP_5D10F aligned on the reference in memory (synthetic: a TD
    at the optimized geometry with the other basis set), theory checks off. Before 22/12/2026 the grid of the pairs of
    TD_6D7F stopped: "NTO coefficients do not match the reference basis"."""
    from quchemreport.data_enrichment import orbitals_on_grid
    from quchemreport.data_enrichment.isovalues import nto_isovalues
    from tests.test_isovalues import IMAGES

    def aligned(models):
        geometry, reference = models[2].results.geometry, models[0].results.geometry
        geometry.elements_3D_coords = reference.elements_3D_coords
        geometry.nuclear_repulsion_energy_from_xyz = reference.nuclear_repulsion_energy_from_xyz
    m = "gaussian/mixed/"
    entries = [{"path": m + "OPT_6D7F.log", "type": "opt", "reference": True},
               {"path": m + "TD_6D7F.log", "type": "td"}, {"path": m + "SP_5D10F.log", "type": "td"}]
    config = Config(**report_config(entries, **{"quality_control.checks.theory": False}))
    out = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        models = process_logfile_list(config, tmp)[1]
        aligned(models)
        result = conformity.tests(models, config)
        cd = init_computed_data(len(models))
        cd.metadata.log_files = [x.metadata.log_file for x in models]
        cd.metadata.ref_log_file_idx = result.ref_log_file_idx
        flags = ComputeFlags(compute_ES_absorption_spectrum=False, compute_ES_CD_spectrum=False,
                             compute_ES_transitions_and_EDD=False)
        compute.extract_simple_data(models, models[result.ref_log_file_idx], cd)
        compute_excited_states(cd, models, result.data_for_discretization, config, flags, STEP,
                               SimpleNamespace(spectra=SimpleNamespace(range_cm=None), nproc=4))
    es = cd.derived.excited_states
    assert es.nto_references == [None, models[1], models[2]]
    assert [x.comp_details.general.basis_set_size for x in models[1:]] == [60, 62]
    for i in (1, 2):
        assert es.nto_pairs[i]
        pair = es.nto_pairs[i][0].pairs[0]
        assert len(pair.hole) == models[i].comp_details.general.basis_set_size
        orbitals_on_grid.nto_picture_grid(es.nto_references[i], pair, IMAGES, 2)
    nto_isovalues(cd, IMAGES, nproc=2)
    assert all(pair.isovalues for i in (1, 2) for state in es.nto_pairs[i] for pair in state.pairs)
