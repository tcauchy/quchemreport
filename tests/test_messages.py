"""Warnings and notes of a report that goes on (review step 11.2, Thomas Cauchy's decisions of
06/12/2026).

Two prefixes only, "Warning:" and "Note:", on the standard error (Unix convention), after the
standard output has been flushed. A lack of memory or a bug in the MEP skips the MEP only: the
lack of memory is a warning that says what to change, the bug a warning with its traceback.
Until then the messages had five forms ("Warning:", "WARNING:", "Warning (POV-Ray):", "Note:",
none), a lack of memory was printed as "ERROR: Memory Exception..." although the report went on,
and a bug of the MEP as one line "Error during MEP computation: ..." without the traceback.
"""
import io
import sys
import types

import pytest

from quchemreport.data_enrichment import electron_count, wavefunction
from quchemreport.utility_services import messages


def test_warning_and_note_on_stderr_with_one_prefix(capsys):
    messages.warning("no MEP map in the report.")
    messages.note("the reference is the first log file.")
    out, err = capsys.readouterr()
    assert out == ""
    assert err == "Warning: no MEP map in the report.\nNote: the reference is the first log file.\n"


def test_stdout_flushed_before_a_message(monkeypatch):
    """Slurm (or 2>&1) writes both streams in one file: the progress line that led to the warning
    must come before it, although the standard output is buffered."""
    shared = io.StringIO()
    buffered = io.StringIO()

    class BufferedStdout:
        def write(self, text):
            buffered.write(text)

        def flush(self):
            shared.write(buffered.getvalue())
            buffered.seek(0)
            buffered.truncate()

    monkeypatch.setattr(sys, "stdout", BufferedStdout())
    monkeypatch.setattr(sys, "stderr", shared)
    print("Computing MEP Maps")
    messages.warning("no MEP map in the report.")
    assert shared.getvalue() == "Computing MEP Maps\nWarning: no MEP map in the report.\n"


def test_bug_warning_prints_the_traceback(capsys):
    try:
        raise ZeroDivisionError("division by zero")
    except ZeroDivisionError:
        messages.bug_warning("the MEP map")
    err = capsys.readouterr().err
    assert err.startswith("Warning: the MEP map is skipped because of an unexpected error: this is a bug")
    assert "Traceback (most recent call last)" in err and "ZeroDivisionError: division by zero" in err


def _mep_without_grid(monkeypatch, worker):
    """compute_MEP_maps with the electron count check passed and the grid computation replaced."""
    monkeypatch.setattr(electron_count, "electron_count_error", lambda ref_data: None)
    monkeypatch.setattr(wavefunction, "compute_MEP_worker_direct", worker)
    return wavefunction.compute_MEP_maps(None, types.SimpleNamespace(), 2, 0.075)


def test_mep_lack_of_memory_is_a_warning_and_skips_the_mep(monkeypatch, capsys):
    # compute_MEP_worker_direct turns the MemoryError of Potential into None
    assert _mep_without_grid(monkeypatch, lambda ref_data, nproc, step: None) is None
    err = capsys.readouterr().err
    assert ("Warning: not enough memory for the MEP map (grid step 0.075 bohr): no MEP in the report. "
            "Run the report on a node with more memory.") in err
    assert "ERROR" not in err and "Traceback" not in err


def test_mep_bug_skips_the_mep_with_its_traceback(monkeypatch, capsys):
    def worker(ref_data, nproc, step):
        raise IndexError("index 3 is out of bounds")

    assert _mep_without_grid(monkeypatch, worker) is None          # the report goes on
    err = capsys.readouterr().err
    assert "Warning: the MEP map is skipped because of an unexpected error: this is a bug" in err
    assert "IndexError: index 3 is out of bounds" in err and "Traceback" in err


@pytest.fixture
def level():
    """Set logging.level for one test, info again afterwards."""
    yield messages.set_level
    messages.set_level("info")


@pytest.mark.parametrize("name, shown", [
    ("debug", {"debug", "info", "note", "warning", "error"}),
    ("info", {"info", "note", "warning", "error"}),
    ("warning", {"warning", "error"}),
    ("error", {"error"}),
])
def test_logging_level_filters_the_terminal(capsys, level, name, shown):
    """logging.level works since 06/12/2026 (review step 12.3): until then warning and error were
    accepted but acted as info."""
    level(name)
    for kind in ("debug", "info", "note", "warning", "error"):
        getattr(messages, kind)(f"a {kind} message")
    out, err = capsys.readouterr()
    printed = {kind for kind in ("debug", "info", "note", "warning", "error") if f"a {kind} message" in out + err}
    assert printed == shown
    assert "a info message" not in err and "a warning message" not in out     # stdout / stderr
    if "debug" in shown:
        assert "a debug message\n" in out


def test_bug_has_no_prefix_and_its_traceback(capsys):
    try:
        raise ZeroDivisionError("division by zero")
    except ZeroDivisionError:
        messages.bug("Unexpected error: this is a bug of QuChemReport.")
    err = capsys.readouterr().err
    assert err.startswith("Unexpected error: this is a bug of QuChemReport.\nTraceback")
