"""A log file whose last step has no normal termination (interrupted job): the completed steps are
read and the last one is ignored with a warning (scanlog.split_logfile_gaussian / _orca). No test
case had one (coverage of 06/12/2026, audit point E4, point 2): the logs below are real test logs
cut by the test (synthetic, Thomas Cauchy's decision of 07/12/2026).
"""
import contextlib
import gzip
import io

import pytest

from quchemreport.parser_engine.scanlog import split_logfile
from tests.datafiles import log


def lines(relpath):
    path = log(relpath)
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fd:
        return fd.readlines()


def split(path, program, tmp_path):
    """(steps, messages on the terminal)."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        steps = split_logfile(str(path), program, str(tmp_path / "steps"))
    return steps, out.getvalue()


@pytest.fixture
def steps_dir(tmp_path):
    (tmp_path / "steps").mkdir()
    return tmp_path


def test_gaussian_second_job_interrupted(steps_dir):
    """Two Gaussian jobs in one file (OPT, then FREQ cut after 300 lines): OPT is read, FREQ ignored."""
    path = steps_dir / "two_jobs.log"
    path.write_text("".join(lines("gaussian/h2co/OPT.log") + lines("gaussian/h2co/FREQ.log")[:300]))
    steps, text = split(path, "gaussian", steps_dir)
    assert len(steps) == 1
    assert "the last step of" in text and "has no 'Normal termination' (interrupted job?); it is ignored" in text


def test_complete_gaussian_jobs_give_no_warning(steps_dir):
    path = steps_dir / "two_jobs.log"
    path.write_text("".join(lines("gaussian/h2co/OPT.log") + lines("gaussian/h2co/FREQ.log")))
    steps, text = split(path, "gaussian", steps_dir)
    assert len(steps) == 2 and "interrupted" not in text


def test_gaussian_link1_step_interrupted(steps_dir):
    """OPT + FREQ in one Link1 job, cut in the FREQ step: the warning is expected. The second step
    starts with " Link1:  Proceeding to internal job step", which split_logfile_gaussian did not
    take as the start of a step until 07/12/2026: the step was ignored without the warning
    (finding of audit point E4)."""
    path = steps_dir / "link1.log"
    path.write_text("".join(lines("gaussian/hcn_ts/OPT_FREQ.log")[:3800]))
    steps, text = split(path, "gaussian", steps_dir)
    assert len(steps) == 1
    assert "interrupted job?" in text


def test_orca_second_job_interrupted(steps_dir):
    """Two ORCA jobs in one file (SP+, then SP- cut after 1000 lines): SP+ is read, SP- ignored."""
    path = steps_dir / "two_jobs.out"
    path.write_text("".join(lines("orca6/h2co/SPplus.out") + lines("orca6/h2co/SPminus.out")[:1000]))
    steps, text = split(path, "orca", steps_dir)
    assert len(steps) == 1
    assert "has no 'Timings for individual modules:' (interrupted job?); it is ignored" in text


def test_complete_link1_job_gives_no_warning(steps_dir):
    path = steps_dir / "link1.log"
    path.write_text("".join(lines("gaussian/hcn_ts/OPT_FREQ.log")))
    steps, text = split(path, "gaussian", steps_dir)
    assert len(steps) == 2 and "interrupted" not in text
