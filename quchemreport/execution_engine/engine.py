"""Execution of a report, from the configuration to the PDF file.

run() calls the stages in order (see docs/architecture.md): reading of the log files,
conformity tests, computations, pictures and report.
"""

import os
import shutil
import tempfile

from threadpoolctl import threadpool_limits

from quchemreport.config.config import Config
from quchemreport.utility_services.parameters import DEFAULT_NPROC
from quchemreport.utility_services.settings import (ImageSettings, Settings, SpectrumSettings, isovalue_rules,
                                                    surface_colors)
from quchemreport.utility_services.spectrum_units import spectrum_axes
from quchemreport.data_enrichment.compute_flags import resolve_compute_flags
from quchemreport.parser_engine.scanlog import process_logfile_list
import quchemreport.quality_check_engine.conformity as conformity
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.data_enrichment.compute import compute_data
from quchemreport.visualization_engine import scene_3d, spectrum_plots
from quchemreport.visualization_engine.generate_visualization import generate_visualization
from quchemreport.report_generator.generate_report import generate_report
from quchemreport.report_generator.export_json import write_results_json
from quchemreport.execution_engine.output_folder import resolve_output_folder
from quchemreport.utility_services import messages
from quchemreport.utility_services.provenance import as_text as provenance_text, run_provenance


def allocated_cores() -> int:
    """Cores this process may use: in a Slurm job, the CPUs reserved per task (SLURM_CPUS_PER_TASK, the
    --cpus-per-task of the script); otherwise the CPUs it may run on (sched_getaffinity: the cores Slurm bound
    to a job without --cpus-per-task, or those of the machine).

    Why SLURM_CPUS_PER_TASK first (measured 15/12/2026, job 63345 on cn02, validation/audits_20261206/point_feng3):
    with --cpus-per-task=3, sched_getaffinity gives 4, because Slurm allocates whole cores (CR_Core) and the node
    has two hardware threads per core; the user reserved 3."""
    reserved = os.environ.get("SLURM_CPUS_PER_TASK", "")
    if reserved.isdigit() and int(reserved) > 0:
        return int(reserved)
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:                      # no sched_getaffinity (macOS)
        return os.cpu_count() or 1


def resolve_nproc(requested: int | None) -> tuple[int, str]:
    """(threads of the run, where the number comes from), for the grids (QMCkl), BLAS / OpenMP (threadpool_limits
    in run) and POV-Ray.

    Why (audit finding F-ENG-3, Thomas Cauchy 14-15/12/2026): the former default, 20 threads, oversubscribed a
    job given fewer cores, or made users reserve 20 cores, which keeps Slurm jobs waiting. resources.nproc is
    kept when given (with a warning above the allocated cores); omitted, the run uses the cores allocated by
    Slurm, or outside Slurm (no SLURM_JOB_ID) the cores of the machine, at most DEFAULT_NPROC (20), so that a run
    on a large shared workstation does not take every core."""
    allocated = allocated_cores()
    if requested:
        if requested > allocated:
            messages.warning(f"resources.nproc is {requested} but this run may use {allocated} cores: the threads "
                             "share them and the run is slower; set nproc to the cores reserved (Slurm: "
                             "--cpus-per-task) or leave it out.")
        return requested, "resources.nproc"
    if "SLURM_JOB_ID" in os.environ:
        return allocated, "the CPUs allocated by Slurm (resources.nproc omitted)"
    used = min(allocated, DEFAULT_NPROC)
    return used, (f"the {allocated} cores of the machine" + (f", at most {DEFAULT_NPROC}" if used < allocated else "")
                  + " (resources.nproc omitted)")


def build_settings(config: Config) -> Settings:
    """Resolve the settings that belong to one run of the report.

    Parameters
    ----------
    config : Config
        Validated YAML, with the spectrum range in the unit of its main axis.

    Returns
    -------
    Settings
        Grid and renderer thread counts, picture settings and axes, with the spectrum range
        in increasing wavenumbers (cm-1) for both the computations and the plots.
    """
    output = config.output
    nproc, source = resolve_nproc(config.resources.nproc)
    messages.info(f"{nproc} threads: {source}.")
    axis, secondary = spectrum_axes(output.spectrum_axis, output.spectrum_secondary_axis)
    range_cm = None
    if output.spectrum_range is not None:
        ends = spectrum_plots.to_cm(axis, output.spectrum_range)
        range_cm = float(min(ends)), float(max(ends))
    images = ImageSettings(
        size=output.image_size,
        reduction_smooth=output.image_grid_reduction,
        reduction_sensitive=output.image_grid_reduction_sensitive,
        camera_views=output.camera_views,
        specular=output.specular,
        povray=scene_3d.renderer_executable(output.renderer, output.povray_executable),
        povray_threads=nproc,
        colors=surface_colors(output.colors.as_dict()),
        isovalues=isovalue_rules(output.isovalues.as_dict()),
    )
    return Settings(nproc=nproc, images=images,
                    spectra=SpectrumSettings(axis=axis, secondary=secondary, range_cm=range_cm))


def copy_yaml(yaml_path: str, folder: str) -> str:
    """Copy the YAML file into the report folder (replacing a former copy); nothing when it is
    already there (a YAML file kept in the folder of its report). Returns the path of the copy. Not
    an own file of output.if_exists (output_folder.OWN_FILES): a YAML file alone is not a report."""
    target = os.path.join(folder, os.path.basename(yaml_path))
    if not (os.path.exists(target) and os.path.samefile(yaml_path, target)):
        shutil.copy2(yaml_path, target)
    return target


def run(config: Config, yaml_path: str | None = None) -> None:
    """Build the report described by a configuration.

    The log files are split into steps in a temporary folder; a stage that finds an
    inconsistency stops the program with a message.

    Parameters
    ----------
    config : Config
        Validated configuration (yaml_loader.load_yaml_config).
    yaml_path : str, optional
        The YAML file (cli.py): copied into the report folder and identified in the provenance.

    Raises
    ------
    ValueError
        No log file could be read.
    """
    # Folder of the report, checked before any computation (output.if_exists): a previous report
    # is not overwritten unless asked
    config.output.set_report_folder(resolve_output_folder(config.output.output_path,
                                                          config.output.molecule_designated_name,
                                                          config.output.if_exists))
    # All the messages, from the start of the run (messages.start_buffer in cli.py), with their
    # time and level, debug included, in quchemreport.log beside the report (Thomas Cauchy's
    # decision of 06/12/2026, review step 12.3): the students read it with the PDF.
    log_path = messages.start_log_file(config.output.report_folder())
    messages.info(f"All the messages of this run are written in {log_path}")
    settings = build_settings(config)
    # Provenance of the run (audit point B1, the maintainer's decisions of 06/12/2026): at the
    # start of quchemreport.log (debug: the terminal shows it only with logging.level debug), so
    # that a run that stops still says what made it; in the report, at the end (generate_report).
    # The YAML file is copied beside the report, so that the report can be made again.
    provenance = run_provenance([str(entry.path.resolve()) for entry in config.logfiles], yaml_path,
                                settings.nproc, settings.images.povray)
    messages.debug("Provenance of this run:\n" + provenance_text(provenance))
    if yaml_path is not None:
        copy_yaml(yaml_path, config.output.report_folder())
    nto = config.output.include.excited_states.natural_transition_orbitals
    if nto.grid_step is not None or nto.nproc is not None:
        messages.note("natural_transition_orbitals.grid_step / nproc are ignored; the NTO images use "
              "the common grid with output.image_grid_reduction and resources.nproc.")

    # The log files are split into steps (<name>_step_<k>.log) in a temporary folder, read only
    # while parsing; it is removed at the end, also when a stage stops with an error. Before
    # 28/11/2026 it was never removed: 574 folders (2.0 GB) in /tmp on the login node (review
    # finding 1.7). A failure to remove it does not fail a finished report.
    # Every BLAS / OpenMP library limited to the threads of the run for the whole run (audit finding F-ENG-3,
    # 15/12/2026): before, only the QMCkl calls were (qmckl_backend), and numpy elsewhere took every core of
    # the node unless the job script set OPENBLAS_NUM_THREADS
    with tempfile.TemporaryDirectory(prefix="quchemreport_", ignore_cleanup_errors=True) as tmpdirname, \
            threadpool_limits(limits=settings.nproc):

        # Parses the logfiles
        messages.info("Parsing input files...")
        # Duration of each stage at debug (messages.timed, audit point E4, 07/12/2026)
        with messages.timed("the reading of the log files"):
            list_logs_files, list_data_models  = process_logfile_list(config, log_storage_path=tmpdirname)

        if (len(list_data_models)) == 0:
            raise QuchemreportError("No calculation could be read from the log files of the YAML file.")
        messages.info(len(list_data_models), "valid files detected.")

        # Check the quality of the data
        messages.info('\nStarting conformity tests.')
        with messages.timed("the conformity tests"):
            validated_data = conformity.tests(list_data_models, config)

        # Resolve which compute function to do based on the user-selection of outputs
        compute_flags = resolve_compute_flags(config)

        # Compute all data needed for the visualization and the generation of the report 
        with messages.timed("the computations"):
            computed_data: ComputedData = compute_data(list_data_models, validated_data, config, compute_flags, settings)
        computed_data.metadata.provenance = provenance

        # Generate the visualizations based on the computed data
        with messages.timed("the pictures"):
            pictures = generate_visualization(computed_data, config, compute_flags, settings)

        # Every number in a JSON file (output.export_json), before the report so that a failure of
        # pdflatex does not lose it; with the warnings of the computations and the pictures
        if config.output.export_json:
            path = write_results_json(computed_data, config.output.molecule_designated_name,
                                      messages.collected_warnings(), pictures)
            messages.info(f"Results written in {path}")

        # Generate the final report based on the computed data. The compilation mode is left
        # to generate_report: "clean" (pdflatex output hidden, .aux and .log removed) unless
        # logging.level is debug. "clean" was passed here until 28/11/2026, so that debug never
        # showed why a compilation failed (review finding 1.11).
        with messages.timed("the report (LaTeX and pdflatex)"):
            generate_report(computed_data, config, colors=settings.images.colors,
                            pictures=pictures)

    # Peak memory of the run, in the terminal and quchemreport.log only (audit finding F-ENG-3, 15/12/2026;
    # messages.peak_memory says why and why not in the PDF or the JSON file)
    line = messages.peak_memory_text(messages.peak_memory())
    if line:
        messages.info(line)
    return
