"""What the report says about the density differences of the excited states when a TD log has no orbitals of its
amplitudes (data_enrichment.excited_states._td_orbitals): the status of the sections (data_enrichment.section_status)
and the note of the table of the vertical excitations (report_generator.excited_states).

Codex review of 5ac4272..b190566 (22/12/2026), findings F3c and F3d, on real logs:
- F3c: the incomplete printed amplitudes of a TD without densities (a TD refused for want of its orbitals, or a log of
  an optimized excited state, whose densities are those of the emission) marked the computed densities of another TD
  approximate; those of the emitting state are now said in the emission section;
- F3d: the table note said "no excitation amplitudes in the log, or no MO coefficients (pop=full gfprint for
  Gaussian)" for every log, an ORCA one or one with its orbitals at another geometry included; it now gives the reason
  recorded for the log, as the status table does.
"""
import contextlib
import io
import tempfile
from dataclasses import fields
from types import SimpleNamespace

import numpy as np
from pylatex import Document

from quchemreport.config.config import Config
from quchemreport.data_enrichment import compute
from quchemreport.data_enrichment.compute_flags import ComputeFlags
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from quchemreport.report_generator.excited_states import render_excited_state_transitions_table
from tests.helpers import report_config
from tests.test_isovalues import IMAGES

STEP = 0.3     # bohr: coarse, enough for the statuses
EXCITED = ("compute_ES_transitions_and_EDD", "compute_ES_NTO", "compute_ES_absorption_spectrum")
EMISSION = ("compute_optimized_ES_transitions_and_EDD",)


def computed(entries, solver="gaussian", flags=EXCITED, change=None):
    """ComputedData of a report of the given YAML entries, computations up to the statuses (compute.compute_data,
    section_status.finalize included), no picture. change(models): alter the parsed models first. Also the console."""
    out = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        config = Config(**report_config(entries, solver, **{"output.output_path": tmp}))
        models = process_logfile_list(config, tmp)[1]
        if change:
            models = change(models) or models
        checked = conformity.tests(models, config)
        compute_flags = ComputeFlags(**{f.name: f.name in flags for f in fields(ComputeFlags)})
        settings = SimpleNamespace(nproc=4, images=IMAGES, spectra=SimpleNamespace(range_cm=None))
        cd = compute.compute_data(models, checked, config, compute_flags, settings, step=STEP)
    return cd, out.getvalue()


def status(cd, section):
    return [(s.status, s.log_file, s.reason) for s in cd.derived.section_status or [] if s.section == section]


def table_note(cd, i):
    """Text of the table of the vertical excitations of log i (its selected states)."""
    doc = Document()
    assert render_excited_state_transitions_table(doc, cd, i, indices=cd.derived.excited_states.selected_indices[i])
    return doc.dumps()


def test_refused_td_does_not_make_the_densities_of_another_approximate():
    """F3c. h2co OPT_noMO (reference, no orbitals), TD_full (its own orbitals, every amplitude printed: complete) and
    TD_noMO (no orbitals: refused; its S4 prints 0.979 of its amplitudes). Before: the densities of TD_full were marked
    approximate by S4 of TD_noMO, which has none."""
    h = "gaussian/h2co/"
    cd, _ = computed([{"path": h + "OPT_noMO.log", "type": "opt", "reference": True},
                      {"path": h + "TD_full.log", "type": "td"}, {"path": h + "TD_noMO.log", "type": "td"}])
    es = cd.derived.excited_states
    assert es.ES_densities[1] is not None and es.ES_densities[2] is None
    assert es.amplitude_norms[2][3] < 0.99            # the incomplete state is there, in the JSON
    rows = status(cd, "excited_states")
    assert ("computed", None, None) in rows
    assert not [r for r in rows if r[0] == "approximate"]
    assert [r[:2] for r in rows if r[0] == "unavailable"] == [("unavailable", "TD_noMO.log")]


def test_emission_logs_are_not_counted_with_the_vertical_excitations():
    """F3c. h2co OPT, TD and OPT_ET1 (opt_es, its state 4 prints 0.979 of its amplitudes): the incomplete amplitudes of
    TD.log only (state 4) make the vertical-excitation densities approximate; OPT_ET1.log was listed too before."""
    h = "gaussian/h2co/"
    cd, _ = computed([{"path": h + "OPT.log", "type": "opt", "reference": True}, {"path": h + "TD.log", "type": "td"},
                      {"path": h + "OPT_ET1.log", "type": "opt_es", "excited_state_number": 1}])
    (row,) = [r for r in status(cd, "excited_states") if r[2] and "incomplete" in r[2]]
    assert row[2].endswith("TD.log: state 4")


def test_incomplete_amplitudes_of_the_emitting_state_make_the_emission_approximate():
    """F3c. acetone T1 optimized with ORCA (OPT_ET1_SOC.out): its printed amplitudes sum to 0.987 (the report said so
    under the emission pictures, the status table did not)."""
    a = "orca6/acetone_soc/"
    cd, _ = computed([{"path": a + "OPT_FREQ.out", "type": ["opt", "freq"], "reference": True},
                      {"path": a + "OPT_ET1_SOC.out", "type": "opt_es", "excited_state_number": 1}],
                     "orca", flags=EMISSION)
    rows = [r for r in status(cd, "emission") if r[2] and "incomplete" in r[2]]
    assert rows == [("approximate", "OPT_ET1_SOC.out", "T1: printed excitation amplitudes incomplete (sum of the "
                     "squared X minus that of the Y 0.987, below 0.99)")]
    assert not [r for r in status(cd, "excited_states") if r[2] and "incomplete" in r[2]]


def test_table_note_gives_the_keywords_of_the_program():
    """F3d. orca7/acetone/TD_noMO.out (real, no orbitals): the note gave the Gaussian keywords."""
    o = "orca7/acetone/"
    cd, _ = computed([{"path": o + "OPT_FREQ.out", "type": ["opt", "freq"], "reference": True},
                      {"path": o + "TD_noMO.out", "type": "td"}], "orca")
    tex = table_note(cd, 1)
    assert "gfprint" not in tex
    assert r"not computed: no orbitals in the TD log" in tex and r"Print{[} P\_MOs {]} 1" in tex     # escape_latex


def test_table_note_gives_the_geometry_refusal():
    """F3d. h2co TD_full (real orbitals and amplitudes) with its coordinates turned by 90 degrees about z (synthetic, as
    the Codex probe): its orbitals are not at the geometry of the reference. The note said that amplitudes or MO
    coefficients were missing, which printing them would not have fixed."""
    def turn(models):
        xyz = np.asarray(models[1].results.geometry.elements_3D_coords).reshape(-1, 3)
        models[1].results.geometry.elements_3D_coords = (xyz @ np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])).reshape(-1).tolist()
    h = "gaussian/h2co/"
    cd, _ = computed([{"path": h + "OPT.log", "type": "opt", "reference": True},
                      {"path": h + "TD_full.log", "type": "td"}], change=turn)
    tex = table_note(cd, 1)
    assert "not computed: the orbitals of the TD log are not at the geometry of OPT.log" in tex
    assert "no MO coefficients" not in tex and "gfprint" not in tex
