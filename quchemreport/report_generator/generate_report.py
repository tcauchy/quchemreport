"""The PDF report: a LaTeX document built with pylatex and compiled with pdflatex.

generate_report fills the document section by section, in this order: log files, molecule,
computational details, wavefunction (orbitals, MEP, population analysis), frequencies,
reactivity (conceptual DFT, Fukui functions), excited states, optimized excited states, other
topologies, atomic coordinates. Each ``fill_*_section`` function creates a section and calls
``render_*`` functions, one per table or figure; a section that receives nothing is left out.
Only the parts asked in ``output.include`` are rendered; ``output.layout`` changes the form only:
``full`` (title page, headers) or ``minimal`` (plain, for supporting information). Until 10/12/2026
the option was ``verbosity``, whose ``si`` and ``text`` also left out tables and pictures.

The pictures are those of the manifest returned by visualization_engine.generate_visualization
(utility_services.picture_manifest: every file written, ``img-log<k>-...png``, see
docs/architecture.md); a picture not drawn is not shown, and a file left in the folder by another
run is not shown either (the report tested the folder until 10/12/2026, audit point E1).

This module builds and compiles the document; the sections are in the modules of the same
package (step 6 of the review, 04/12/2026): logfiles, molecule (also the other topologies and
the atomic coordinates), computational_details, wavefunction (also the energies of the logs),
frequencies, reactivity, excited_states (also the spin-orbit couplings),
optimized_excited_states; layout holds the helpers they share.
"""

import os
import subprocess
from pylatex import Document
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.config.config import Config, OutputInclude
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.utility_services.settings import SurfaceColors
from quchemreport.report_generator.computational_details import fill_computational_details_section
from quchemreport.report_generator.excited_states import fill_excited_states_section
from quchemreport.report_generator.frequencies import fill_frequencies_section
from quchemreport.report_generator.layout import generate_empty_document, sanitize_filename
from quchemreport.report_generator.logfiles import fill_logfiles_details_section
from quchemreport.report_generator.molecule import (
    fill_additional_molecule_representations_section,
    fill_atomic_coordinates_section,
    fill_molecule_section)
from quchemreport.report_generator.optimized_excited_states import fill_optimized_excited_states_section
from quchemreport.report_generator.provenance import fill_provenance_section
from quchemreport.report_generator.section_status import fill_section_status_section
from quchemreport.report_generator.reactivity import fill_reactivity_section
from quchemreport.report_generator.wavefunction import fill_wavefunction_section
from quchemreport.utility_services import messages


# TODO : NEED TO THINK ABOUT THE MAX VALUE

# Number of "!" errors of the LaTeX log quoted in the message of a failed compilation
LATEX_ERRORS_SHOWN = 5


class ReportError(QuchemreportError):
    """The PDF report could not be compiled (cli.py prints the message and exits with status 1)."""


def render_report_document(reportFile: str, output_dir: str, doc: Document, mode: str) -> None:
    """Write the .tex file and compile it with pdflatex in the output folder.

    Parameters
    ----------
    reportFile : str
        Path of the report without extension (``.tex`` and ``.pdf`` are added).
    output_dir : str
    doc : pylatex Document
    mode : str
        ``"clean"``: hide the pdflatex output and remove the auxiliary files (only after a
        successful compilation).

    Raises
    ------
    ReportError
        pdflatex could not be started, returned a non-zero status or wrote no PDF. The .tex,
        .log and .aux files, and the PDF if any, are kept.
    """
    # pylatex removes the LaTeX auxiliary files by default (clean_tex=True); clean_tex=False keeps
    # them (debug).
    if not os.path.isdir(output_dir):
        os.makedirs(output_dir)
    
    texFile = reportFile + ".tex"
    if (os.path.isfile(texFile)) :
        os.remove(texFile)
    
    pdfFile = reportFile + ".pdf"
    if (os.path.isfile(pdfFile)) :
        os.remove(pdfFile)
    
    # LaTeX needs the report folder for the relative picture paths. Set it for the child
    # process so that generating a report cannot move other work in the parent process.
    doc.generate_tex(reportFile)
    # No --shell-escape (removed 04/12/2026, review finding 2.7): it lets the .tex file run shell
    # commands, and the report needs none. It had been added to include SVG pictures, which did
    # not work. The 9 reference reports compile to the same text and number of pages without it.
    # One pass is enough: the "Rerun" warnings come from \label never referenced and lastpage
    # never used; a second pass gives the same text (4 reference reports, 04/12/2026).
    cmd = ["pdflatex", "-interaction=nonstopmode", os.path.basename(reportFile)]
    try:
        status = subprocess.run(cmd, cwd=output_dir, stdout=subprocess.DEVNULL if mode == "clean" else None,
                                check=False).returncode
    except OSError as error:
        raise ReportError(f"pdflatex could not be started ({error.strerror}): a LaTeX distribution "
                          f"with pdflatex must be in the PATH. The LaTeX source is kept: {texFile}") from error

    # Until 04/12/2026 the status was ignored: a failed compilation printed "Probably a LateX
    # error.", removed the .log in clean mode and exited with status 0, so Slurm jobs and scripts
    # saw a success (review finding 2.7; Codex, 02/12/2026: fake pdflatex returning 7, exit 0).
    # A non-zero status with a PDF is a failure too (Thomas Cauchy, 04/12/2026): nonstopmode
    # goes on after an error and the PDF may miss part of the report.
    messages.debug(f"pdflatex: {' '.join(cmd)} in {output_dir} -> return code {status}")
    if status != 0 or not os.path.isfile(pdfFile):
        raise ReportError(latex_failure_message(reportFile, status))

    # Cleaning auxilares files
    if mode=="clean" :
        if os.path.isfile(reportFile+'.aux') :
            os.remove(reportFile+'.aux')
        if os.path.isfile(reportFile+'.log') :
            os.remove(reportFile+'.log')
    #       if os.path.isfile(reportFile+'.tex') :
    #          os.remove(reportFile+'.tex')
    
    # Ending message
    messages.info('Report file is ' + reportFile + ".pdf")


def latex_failure_message(reportFile: str, status: int) -> str:
    """Message of a failed compilation: exit status, PDF, path of the LaTeX log and its first
    errors (lines starting with "!", each with the next line, which gives the line number).

    Parameters
    ----------
    reportFile : str
        Path of the report without extension.
    status : int
        Exit status of pdflatex.

    Returns
    -------
    str
    """
    pdfFile, logFile = reportFile + ".pdf", reportFile + ".log"
    pdf = (f"the PDF was written but may be incomplete: {pdfFile}" if os.path.isfile(pdfFile)
           else "no PDF was written")
    message = f"pdflatex failed (exit status {status}): {pdf}. LaTeX source: {reportFile}.tex"
    if not os.path.isfile(logFile):
        return message + "; no LaTeX log."
    with open(logFile, encoding="latin-1") as fd:     # pdflatex logs are not always UTF-8
        lines = fd.read().splitlines()
    errors = [" ".join(lines[i:i + 2]).strip() for i, line in enumerate(lines) if line.startswith("!")]
    message += f"; LaTeX log: {logFile}"
    if errors:
        message += ". First errors: " + " | ".join(errors[:LATEX_ERRORS_SHOWN])
    return message + "."


def generate_report(computed_data: ComputedData, config: Config, *,
                    colors: SurfaceColors, pictures: PictureManifest, mode: str = "unset") -> None:
    
    """Build and compile the report.

    The report is ``<output_path>/<molecule_designated_name>/<name>_<layout>_report.pdf``.

    Parameters
    ----------
    computed_data : ComputedData
    config : Config
    colors : SurfaceColors
        Iso-surface colours, shared with the renderer so that captions match the pictures.
    pictures : PictureManifest
        The pictures drawn (generate_visualization): their files, which the report shows, their
        iso-values and the iso-value rules, given in the captions.
    mode : str, optional
        Compilation mode; forced to ``"clean"`` unless ``logging.level`` is debug.
    """
    messages.info("\n=================================================================")
    messages.info(" Report Generation")
    messages.info("=================================================================")
    
    # Form of the report (output.layout): full has a decorated layout, pretty but not suited to a
    # conversion to a word processor; minimal has a plain title, for supporting information. The content
    # is the same, decided by output.include (until 10/12/2026 the verbosity si and text also left out
    # content; validation/audits_20261206/point_layout/PLAN.md).
    layout = config.output.layout
    
    if config.logging.level != "debug":
        mode = "clean"

    # Get output_dir
    designated_name = config.output.molecule_designated_name
    output_dir = config.output.report_folder()

    # Report file
    # <name>_<layout>_report: pylatex adds .tex, pdflatex .pdf; the full reports keep the name they had
    # with verbosity full (Thomas Cauchy, 10/12/2026), minimal gives _minimal_report (si: _si_report
    # before). Named <...>_report.txt.pdf until
    # 07/12/2026 (audit point E4, Thomas Cauchy's decision): the ".txt" came from an older text
    # report (2025) and made the PDF look like a text file.
    reportName = f"{sanitize_filename(designated_name)}_{sanitize_filename(layout)}_report"
    reportFile = output_dir + reportName
    
    config_output: OutputInclude = config.output.include
    
    # Generate Document (LaTeX for now)
    doc = generate_empty_document(layout)
    
    # Molecule first, then the log files (Thomas Cauchy, 27/11/2026: the report opens on what
    # was computed; the charge and multiplicity of every log are in the table of the logs)
    fill_molecule_section(doc, output_dir, computed_data, designated_name, layout, config_output,
                          config.output.dipole_convention, pictures=pictures)
    fill_logfiles_details_section(doc, computed_data, config)
    
    # Fill Computationals Details Section
    if config_output.computational_details:
        fill_computational_details_section(doc, computed_data)
    
    # Fill Wavefunction Section
    fill_wavefunction_section(doc, output_dir, computed_data, layout, config_output, config, colors=colors, pictures=pictures)
    
    # Fill Frequencies Section
    fill_frequencies_section(doc, computed_data, config_output, config)
    
    # Fill NMR Section
    # TODO : fill_NMR_section(doc, computed_data, layout)

    # Fill Reactivity Section
    fill_reactivity_section(doc, output_dir, computed_data, layout, config_output, colors=colors, pictures=pictures)
    
    # Fill Excited States Section
    fill_excited_states_section(doc, output_dir, computed_data, layout, config_output, colors=colors, pictures=pictures)
    
    # Fill Optimized Excited States Section
    fill_optimized_excited_states_section(doc, output_dir, computed_data, layout, config, config_output, colors=colors, pictures=pictures)
    
    # Optionally fill with a new section for the additional molecule representations
    if config_output.molecule.molecule_representation:
        fill_additional_molecule_representations_section(doc, computed_data, pictures=pictures)
    
    # Optionally fill with a new section for the additional Atomic Coordinates
    if config_output.molecule.atomic_coordinates:
        fill_atomic_coordinates_section(doc, computed_data)

    # What was computed, approximate, unavailable, not requested or failed (audit point B3, 08/12/2026)
    fill_section_status_section(doc, computed_data)

    # Provenance of the run, last (audit point B1, 06/12/2026): short in every report, full in a full one
    fill_provenance_section(doc, computed_data, layout)
    
    # Generate Report Document (LaTeX for now)
    render_report_document(reportFile, output_dir, doc, mode)
