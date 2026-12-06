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

Why the logging module (Thomas Cauchy's question of 06/12/2026): it gives the levels that make
logging.level work (until then only debug differed from info: warning and error were accepted
without effect) and can send one message to several places. It does not replace the
exceptions: a message does not stop the program.

Until 06/12/2026 (step 11.2) about sixty prints wrote "Warning:", "WARNING:", "Warning
(POV-Ray):", "Note:", "ERROR:" (for a lack of memory after which the report went on) or no
prefix at all, some on the standard output and some on the standard error.
"""

import logging
import sys

NOTE = 25
logging.addLevelName(NOTE, "NOTE")

LOGGER = logging.getLogger("quchemreport")
LOGGER.setLevel(logging.DEBUG)   # the handlers choose what they show
LOGGER.propagate = False         # not again through a handler of the root logger

LEVELS = {"debug": logging.DEBUG, "info": logging.INFO, "warning": logging.WARNING,
          "error": logging.ERROR}
PREFIXES = {NOTE: "Note: ", logging.WARNING: "Warning: ", logging.ERROR: "Error: "}


class _Terminal(logging.StreamHandler):
    """Handler writing to sys.stdout or sys.stderr as they are when the message is emitted (the
    tests and the redirections replace them after this module is imported)."""

    def __init__(self, name, test):
        super().__init__()
        self.name = name
        self.addFilter(lambda record: test(record.levelno))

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


_STDOUT = _Terminal("stdout", lambda level: level < NOTE)
_STDERR = _Terminal("stderr", lambda level: level >= NOTE)
for _handler in (_STDOUT, _STDERR):
    _handler.setFormatter(_Prefixed("%(message)s"))
    _handler.setLevel(logging.INFO)
    LOGGER.addHandler(_handler)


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
    LOGGER.warning(text)


def error(text: str) -> None:
    """Why the report stops (cli.py, for an input error: utility_services.errors)."""
    LOGGER.error(text)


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
