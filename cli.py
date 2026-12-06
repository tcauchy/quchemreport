"""Command line of QuChemReport: ``python cli.py -c report.yaml``.

Builds the report described by the YAML file. The program exits with status 1 when it stops:

- an error of the input (utility_services.errors.QuchemreportError: log files that do not form
  one report, a wrong option of the YAML file, a LaTeX failure...) prints ``Error: <message>``,
  with the traceback only when ``logging.level`` is debug;
- any other exception is a bug of the program: its traceback is always printed, so that the
  user can send it to the developers (Thomas Cauchy's decision of 06/12/2026, review step 11;
  until then it was printed in debug only, and a bug was shown as ``engine error: <message>``
  like an error of the input).

The messages go to the standard error, after the standard output has been flushed: Slurm writes
both in the same file, and the buffered standard output would otherwise come after them.
"""

import argparse
import sys
import warnings

# Mayavi imports pkg_resources, whose deprecation warning (a UserWarning of setuptools) was the only
# line of the standard error of a report without any problem (06/12/2026, setuptools of the
# environment): the users are told to read the .err file of their Slurm jobs, where an empty file
# must mean no problem (review step 12.1). Only this message is filtered, before Mayavi is imported.
warnings.filterwarnings("ignore", message="pkg_resources is deprecated as an API", category=UserWarning)

import quchemreport.execution_engine.engine as engine  # noqa: E402 (after the warning filter)
from quchemreport.config.YAML_loader import load_yaml_config
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.utility_services import messages


def main():
    """Read the YAML file given with -c/--config and run the report."""
    parser = argparse.ArgumentParser(description="Command-line interface for running quchemreport.")
    parser.add_argument("-c", "--config", required=True, help="Path to the YAML configuration file.")
    args = parser.parse_args()

    # every message is kept for quchemreport.log, written in the report folder once it is known
    messages.start_buffer()
    config = None
    try:
        config = load_yaml_config(args.config)
        messages.set_level(config.logging.level)
        engine.run(config, yaml_path=args.config)
    except QuchemreportError as error:
        messages.error(str(error))
        messages.debug_traceback()      # with logging.level debug, and in quchemreport.log
        sys.exit(1)
    except Exception:
        messages.bug("Unexpected error: this is a bug of QuChemReport. Please send the lines below, the "
                     "YAML file and the log files to the developers.")
        sys.exit(1)
    finally:
        messages.stop_log_file()


if __name__ == "__main__":
    main()
