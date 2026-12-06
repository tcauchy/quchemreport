"""Errors that stop a report because of its input, as opposed to a bug of the program.

Every error that the user can fix (log files that do not form one report, a wrong option of the
YAML file, a folder that already holds a report, a LaTeX failure) is a QuchemreportError, or a
subclass: cli.py prints its message, without the Python traceback, and exits with status 1.
Any other exception is a bug of the program: cli.py prints the traceback too, which is what the
developers need to fix it.

Why (review finding 2.6, step 11, Thomas Cauchy's decision of 06/12/2026): until then the
conformity tests printed "ERROR: ..." and called sys.exit(1) 15 times, the output folder raised
a SystemExit, the YAML loader a ValueError, and cli.py printed every exception as
"engine error: ..." with the traceback in debug only, so that a bug and a wrong input looked the
same and the traceback of a bug was lost unless the user had chosen logging.level: debug.
The messages are written for chemists: what is wrong, in which log file, and what to change.
"""


class QuchemreportError(Exception):
    """The input cannot give a report; the message tells the user what to change."""
