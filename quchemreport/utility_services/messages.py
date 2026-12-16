"""Messages printed while a report is built: progress, notes, warnings, errors (Python logging).

Levels, from the most detailed (review step 12.3, Thomas Cauchy's decisions of 06/12/2026):

- ``debug``: details of the tests and of the computations (``logging.level: debug``);
- ``info``: progress of the computation;
- ``note`` (between info and warning): information, nothing is lost (an option switched on by
  another one, a choice made among several log files...);
- ``warning``: something will be missing from the report, or a result is doubtful; the text
  says what is missing and, when the user can do something about it, what to change;
- ``error``: the report stops (the exception is raised where the problem is found; cli.py
  prints it with ``error`` or, for a bug, ``bug`` with the traceback).

On the terminal, debug and info go to the standard output, notes, warnings and errors to the
standard error with the prefixes "Note:", "Warning:", "Error:" (Unix convention, decision of
11.2): a user who sends the progress to a file, or reads the .out file of a Slurm job, still sees
the problems on the terminal or in the .err file. ``logging.level`` sets the least important
level shown on the terminal (``info`` by default; ``warning`` hides the progress and the notes,
``error`` keeps the errors only). The standard output is flushed before a line of the standard
error, so that, when both go to one file (``2>&1``, Slurm without --error), a warning comes after
the progress lines that led to it.

Every message also goes, with all the details (debug) and its time, to the file quchemreport.log
of the report folder (Thomas Cauchy's decision of 06/12/2026): cli.py keeps the messages from the
start (start_buffer) and the engine writes them to the file once the folder is known
(start_log_file), then every new one. An error of the YAML file, before that, is on the terminal
only. The messages of cclib go to the file only (decision of 06/12/2026): they are details of the
reading of the logs (cclib_stream), shown on the terminal with logging.level debug.

Why the logging module (Thomas Cauchy's question of 06/12/2026): it gives the levels that make
logging.level work (until then only debug differed from info: warning and error were accepted
without effect) and can send one message to several places. It does not replace the
exceptions: a message does not stop the program.

Until 06/12/2026 (step 11.2) about sixty prints wrote "Warning:", "WARNING:", "Warning
(POV-Ray):", "Note:", "ERROR:" (for a lack of memory after which the report went on) or no
prefix at all, some on the standard output and some on the standard error.
"""

import contextlib
import logging
import logging.handlers
import os
import sys
import time

NOTE = 25
logging.addLevelName(NOTE, "NOTE")

LOGGER = logging.getLogger("quchemreport")
LOGGER.setLevel(logging.DEBUG)   # the handlers choose what they show
LOGGER.propagate = False         # not again through a handler of the root logger

LOG_FILE_NAME = "quchemreport.log"
LEVELS = {"debug": logging.DEBUG, "info": logging.INFO, "warning": logging.WARNING,
          "error": logging.ERROR}
PREFIXES = {NOTE: "Note: ", logging.WARNING: "Warning: ", logging.ERROR: "Error: "}


class _Terminal(logging.StreamHandler):
    """Handler writing to sys.stdout or sys.stderr as they are when the message is emitted (the
    tests and the redirections replace them after this module is imported)."""

    def __init__(self, name, test):
        super().__init__()
        self.name = name
        self.addFilter(lambda record: test(record.levelno, getattr(record, "stderr", False)))

    @property
    def stream(self):
        return getattr(sys, self.name)

    @stream.setter
    def stream(self, value):
        pass

    def emit(self, record):
        if self.name == "stderr":
            sys.stdout.flush()
        super().emit(record)
        self.flush()


class _Prefixed(logging.Formatter):
    """The message, after "Note: ", "Warning: " or "Error: " (none for a record logged with
    extra={"prefix": False}); the traceback of logger.exception after it."""

    def format(self, record):
        text = super().format(record)
        if getattr(record, "prefix", True):
            text = PREFIXES.get(record.levelno, "") + text
        return text


_STDOUT = _Terminal("stdout", lambda level, stderr: level < NOTE and not stderr)
_STDERR = _Terminal("stderr", lambda level, stderr: level >= NOTE or stderr)
for _handler in (_STDOUT, _STDERR):
    _handler.setFormatter(_Prefixed("%(message)s"))
    _handler.setLevel(logging.INFO)
    LOGGER.addHandler(_handler)
_buffer = None   # messages kept until the file is opened (start_buffer)
# the warnings of the run, for the JSON export of the results (report_generator.export_json, audit point
# B2, 08/12/2026)
_warnings: list = []
_file = None     # handler of quchemreport.log (start_log_file)


def start_buffer() -> None:
    """Keep every message (debug included) from now on, for the file quchemreport.log opened
    later (start_log_file). Called by cli.py only: a program that does not open the file does not
    keep them."""
    global _buffer
    _warnings.clear()
    if _buffer is None:
        _buffer = logging.handlers.MemoryHandler(capacity=1_000_000, flushLevel=logging.CRITICAL + 1)
        _buffer.setLevel(logging.DEBUG)
        LOGGER.addHandler(_buffer)


def start_log_file(folder: str) -> str:
    """Write every message, with its time and level, to <folder>/quchemreport.log (replaced if it
    exists), the messages kept since start_buffer first.

    The file is not one of the files of a report that output.if_exists looks for: a run that
    stopped early (a wrong option) leaves it alone in the folder, and the next run must not take
    it for a report.

    Parameters
    ----------
    folder : str
        Folder of the report (created if needed).

    Returns
    -------
    str
        Path of the file.
    """
    global _buffer, _file
    if _file is not None:        # a file already open (another report in the same process)
        LOGGER.removeHandler(_file)
        _file.close()
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, LOG_FILE_NAME)
    _file = logging.FileHandler(path, mode="w", encoding="utf-8")
    _file.setLevel(logging.DEBUG)
    _file.setFormatter(logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%Y-%m-%d %H:%M:%S"))
    if _buffer is not None:
        _buffer.setTarget(_file)
        _buffer.flush()
        LOGGER.removeHandler(_buffer)
        _buffer.close()
        _buffer = None
    LOGGER.addHandler(_file)
    return path


def stop_log_file() -> None:
    """Close quchemreport.log, or drop the messages kept for it when it was never opened (a run
    stopped before its folder was known, e.g. by a wrong option of the YAML file)."""
    global _file, _buffer
    if _file is not None:
        LOGGER.removeHandler(_file)
        _file.close()
        _file = None
    if _buffer is not None:
        LOGGER.removeHandler(_buffer)
        _buffer.close()
        _buffer = None


class _CclibStream:
    """Stream given to cclib (ccopen logstream): each line its logger writes becomes a debug
    message, in the file and, with logging.level debug, on the terminal."""

    def write(self, text):
        text = text.rstrip("\n")
        if text:
            LOGGER.debug(f"cclib: {text}")

    def flush(self):
        pass


cclib_stream = _CclibStream()


def set_level(level: str) -> None:
    """Least important level shown on the terminal (logging.level of the YAML file).

    Parameters
    ----------
    level : str
        debug, info (default), warning or error.
    """
    for handler in (_STDOUT, _STDERR):
        handler.setLevel(LEVELS[level])


def is_debug() -> bool:
    """Whether the terminal shows the debug messages (logging.level: debug)."""
    return _STDOUT.level == logging.DEBUG


def _joined(parts, sep):
    """The parts as print writes them (str of each, joined by sep)."""
    return sep.join(str(part) for part in parts)


def debug(*parts, sep: str = " ") -> None:
    """Detail for the developers or a careful user (logging.level: debug); the arguments as for
    print (the "if verbose: print(...)" of the code were converted to it on 06/12/2026)."""
    LOGGER.debug(_joined(parts, sep))


def info(*parts, sep: str = " ") -> None:
    """Progress of the computation; the arguments as for print (the progress prints were
    converted to it on 06/12/2026)."""
    LOGGER.info(_joined(parts, sep))


def note(text: str) -> None:
    """Information for the user, nothing is lost.

    Parameters
    ----------
    text : str
        The information; no prefix.
    """
    LOGGER.log(NOTE, text)


def warning(text: str) -> None:
    """Something will be missing from the report, or a result is doubtful.

    Parameters
    ----------
    text : str
        What is missing or doubtful, and what the user can change; no prefix.
    """
    _warnings.append(text)
    LOGGER.warning(text)


def collected_warnings() -> list:
    """The warnings given since start_buffer (or since the start of the program), in order."""
    return list(_warnings)


def error(text: str) -> None:
    """Why the report stops (cli.py, for an input error: utility_services.errors)."""
    LOGGER.error(text)


def debug_traceback() -> None:
    """Traceback of the exception being handled, at the debug level but on the standard error
    (cli.py: the traceback of an input error, shown with logging.level debug)."""
    LOGGER.debug("Traceback of this error:", exc_info=True, extra={"stderr": True})


def bug(text: str) -> None:
    """A bug stopped the report: the text, without prefix, then the traceback of the exception
    being handled (cli.py, in an except block)."""
    LOGGER.error(text, exc_info=True, extra={"prefix": False})


def bug_warning(skipped: str) -> None:
    """Print a warning for an unexpected exception (a bug) after which one part is skipped.

    To be called inside an ``except Exception`` block. The report goes on without that part
    (Thomas Cauchy's decision of 06/12/2026 for the MEP: a bug of the MEP must not cost the
    rest of the report), but the traceback is printed, as for every bug (step 11.1), so that
    the user can send it to the developers.

    Parameters
    ----------
    skipped : str
        The part of the report that is skipped, e.g. "the MEP map" (lower case: it follows "Warning: ").
    """
    LOGGER.warning(f"{skipped} is skipped because of an unexpected error: this is a bug of "
                   "QuChemReport. Please send the lines below, the YAML file and the log files to "
                   "the developers.", exc_info=True)


@contextlib.contextmanager
def timed(step: str):
    """Duration of one step of the run, at debug: in quchemreport.log, on the terminal only with
    logging.level debug (the maintainer's decision of 07/12/2026, audit point E4: until then no
    duration was written anywhere, and a user could not see which part of a long run on the
    cluster was slow). A step that stops with an exception gives its duration too.

    With the peak memory of the run so far (peak_memory; audit finding F-ENG-3, 15/12/2026), so that the
    step that raises the peak can be found from quchemreport.log, as the external sampler of
    studies/2026-12-06-audits/point_memory did from outside.

    Usage: ``with messages.timed("MEP maps"): ...``"""
    start = time.perf_counter()
    stopped = True
    try:
        yield
        stopped = False
    finally:
        peak = peak_memory()
        debug(f"Duration of {step}: {time.perf_counter() - start:.1f} s" + (" (stopped)" if stopped else "")
              + (f", peak memory so far {peak:.1f} GiB" if peak else ""))


def peak_memory() -> float | None:
    """Peak resident memory of this process in GiB, or None where the operating system does not give it (no module
    resource).

    Why (audit finding F-ENG-3 / F-USE-2, Thomas Cauchy 15/12/2026): nothing told users how much memory a
    report needs, so --mem was reserved by guess; the cluster does not enforce it and a node that swaps runs
    slower (gn03, 11/12/2026: +53 %). getrusage costs nothing and needs no dependency. It counts resident
    memory only: on a node that swaps, the need is underestimated (docs/running.md). Written to the terminal and
    quchemreport.log only, never to the PDF or the JSON file (Thomas Cauchy, 15/12/2026): it describes the
    machine, not the molecule, and it changes from run to run. ru_maxrss is in KiB on Linux, in bytes on macOS.

    POV-Ray and pdflatex are not counted. Until 16/12/2026 a second figure gave RUSAGE_CHILDREN as "largest of
    POV-Ray and pdflatex"; it was always the peak of this process, because Linux keeps in ru_maxrss the copy of
    the parent that exists before exec ("pdflatex --version" started from a process of 1.5 GiB counts 1.5 GiB).
    Their own memory, measured on 16/12/2026 (VmHWM after exec), is small: POV-Ray 0.03 to 0.13 GiB (scenes of 2
    and 7 MB, 300 and 2000 pixels), pdflatex 0.05 GiB (camphor report)."""
    try:
        import resource
    except ImportError:                          # not a Unix system
        return None
    unit = 1 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * unit / 2**30


def peak_memory_text(peak: float | None) -> str:
    """Line of the end of the run for peak_memory, e.g. "Peak memory: 12.6 GiB; ..."; "" without a measure."""
    if not peak:
        return ""
    return (f"Peak memory: {peak:.1f} GiB; resident memory only, see docs/running.md before reserving memory "
            "in a job.")
