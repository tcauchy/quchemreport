"""Peak memory of a run (audit finding F-ENG-3, commit B; Thomas Cauchy 15/12/2026): messages.peak_memory and the
line of the end of the run, in the terminal and quchemreport.log only (never in the PDF or the JSON file).

Run (see tests/README.md): tests/run_tests.sh -k peak_memory
"""
import logging
from types import SimpleNamespace

from quchemreport.utility_services import messages


def test_peak_memory_of_this_process():
    peak = messages.peak_memory()
    assert 0.01 < peak < 1000                                # GiB: a Python process with numpy, not KiB nor bytes


def test_units_linux_and_macos(monkeypatch):
    import resource
    monkeypatch.setattr(resource, "getrusage", lambda who: SimpleNamespace(ru_maxrss=2 * 1024**2))
    monkeypatch.setattr(messages.sys, "platform", "linux")
    assert messages.peak_memory() == 2.0                 # KiB on Linux: 2 GiB
    monkeypatch.setattr(messages.sys, "platform", "darwin")
    assert messages.peak_memory() == 2.0 / 1024   # bytes on macOS


def test_end_line():
    # One figure: the second one, "largest of POV-Ray and pdflatex", was always that of QuChemReport (16/12/2026)
    line = messages.peak_memory_text(12.63)
    assert line.startswith("Peak memory: 12.6 GiB; ") and line.count("GiB") == 1
    assert messages.peak_memory_text(None) == ""


def test_timed_gives_the_peak_so_far(caplog):
    with caplog.at_level(logging.DEBUG, logger=messages.LOGGER.name):
        with messages.timed("a step"):
            pass
    assert any("Duration of a step:" in r.getMessage() and "peak memory so far" in r.getMessage()
               for r in caplog.records)
