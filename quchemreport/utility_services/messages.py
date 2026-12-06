"""Warnings and notes printed while a report is built (the report itself goes on).

Two kinds only, each with its own prefix:

- ``warning``: something will be missing from the report, or a result is doubtful; the text says
  what is missing and, when the user can do something about it, what to change;
- ``note``: information, nothing is lost (an option switched on by another one, a choice made
  among several log files...).

Both go to the standard error (Unix convention, Thomas Cauchy's decision of 06/12/2026, review
step 11.2): the standard output keeps the progress of the computation, and a user who sends it
to a file (or a Slurm .out file) still sees the warnings on the terminal (or in the .err file).
The standard output is flushed first so that, when both are written to the same file
(``2>&1``), a warning comes after the progress lines that led to it.

Why one function (review step 11.2): until then about sixty print calls wrote "Warning:",
"WARNING:", "Warning (POV-Ray):", "Note:", "ERROR:" (for a lack of memory after which the
report went on) or no prefix at all, some on the standard output and some on the standard
error. Errors that stop the report are exceptions (utility_services.errors), not messages.
"""

import sys
import traceback


def _emit(prefix: str, text: str) -> None:
    """Print ``<prefix>: <text>`` on the standard error, after the standard output."""
    sys.stdout.flush()
    print(f"{prefix}: {text}", file=sys.stderr, flush=True)


def warning(text: str) -> None:
    """Print a warning: something will be missing from the report, or a result is doubtful.

    Parameters
    ----------
    text : str
        What is missing or doubtful, and what the user can change; no prefix.
    """
    _emit("Warning", text)


def note(text: str) -> None:
    """Print a note: information for the user, nothing is lost.

    Parameters
    ----------
    text : str
        The information; no prefix.
    """
    _emit("Note", text)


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
    _emit("Warning", f"{skipped} is skipped because of an unexpected error: this is a bug of "
          "QuChemReport. Please send the lines below, the YAML file and the log files to the "
          "developers.")
    traceback.print_exc(file=sys.stderr)
    sys.stderr.flush()
