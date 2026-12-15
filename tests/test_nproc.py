"""Threads of a run (audit finding F-ENG-3; Thomas Cauchy 14-15/12/2026): resources.nproc when given, else the
cores allocated by Slurm, else the cores of the machine at most DEFAULT_NPROC (20); a warning above the allocated
cores. execution_engine.engine.resolve_nproc.

Run (see tests/README.md): tests/run_tests.sh -k nproc
"""
from quchemreport.execution_engine import engine
from quchemreport.utility_services import messages
from quchemreport.utility_services.parameters import DEFAULT_NPROC


def _cores(monkeypatch, n, slurm, per_task=None):
    monkeypatch.setattr(engine.os, "sched_getaffinity", lambda pid: set(range(n)), raising=False)
    if slurm:
        monkeypatch.setenv("SLURM_JOB_ID", "1")
    else:
        monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    if per_task is None:
        monkeypatch.delenv("SLURM_CPUS_PER_TASK", raising=False)
    else:
        monkeypatch.setenv("SLURM_CPUS_PER_TASK", str(per_task))


def test_omitted_in_slurm_uses_the_allocated_cores(monkeypatch):
    _cores(monkeypatch, 4, slurm=True)
    assert engine.resolve_nproc(None) == (4, "the CPUs allocated by Slurm (resources.nproc omitted)")
    _cores(monkeypatch, 32, slurm=True)                 # a whole node allocated: no cap
    assert engine.resolve_nproc(None)[0] == 32


def test_omitted_outside_slurm_is_capped(monkeypatch):
    _cores(monkeypatch, 64, slurm=False)
    nproc, source = engine.resolve_nproc(None)
    assert nproc == DEFAULT_NPROC == 20 and "64 cores of the machine, at most 20" in source
    _cores(monkeypatch, 8, slurm=False)
    assert engine.resolve_nproc(None) == (8, "the 8 cores of the machine (resources.nproc omitted)")


def test_given_value_kept_with_a_warning_above_the_allocated_cores(monkeypatch):
    warned = []
    monkeypatch.setattr(messages, "warning", lambda text, *a, **k: warned.append(text))
    _cores(monkeypatch, 4, slurm=True)
    assert engine.resolve_nproc(4) == (4, "resources.nproc") and not warned
    assert engine.resolve_nproc(16) == (16, "resources.nproc")
    assert len(warned) == 1 and "resources.nproc is 16 but this run may use 4 cores" in warned[0]


def test_cpus_per_task_wins_over_the_affinity(monkeypatch):
    # job 63345 (cn02): --cpus-per-task=3, sched_getaffinity 4 (whole cores, two hardware threads each)
    _cores(monkeypatch, 4, slurm=True, per_task=3)
    assert engine.resolve_nproc(None)[0] == 3
