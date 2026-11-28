"""Execution of a report, from the configuration to the PDF file.

run() calls the stages in order (see docs/architecture.md): reading of the log files,
conformity tests, computations, pictures and report.
"""

import json
import tempfile
import traceback
from typing import List

from quchemreport.config.config import Config
from quchemreport.data_enrichment.compute_flags import resolve_compute_flags
from quchemreport.parser_engine.scanlog import process_logfile_list
import quchemreport.quality_check_engine.conformity as conformity
from quchemreport.utility_services.computed_data import ComputedData
from quchemreport.data_enrichment.compute import compute_data
from quchemreport.visualization_engine.generate_visualization import generate_visualization
from quchemreport.report_generator.generate_report import generate_report


def run(config: Config):
    # Config implicitly validated when the object is created
    """Build the report described by a configuration.

    The log files are split into steps in a temporary folder; a stage that finds an
    inconsistency stops the program with a message.

    Parameters
    ----------
    config : Config
        Validated configuration (YAML_loader.load_yaml_config).

    Raises
    ------
    ValueError
        No log file could be read.
    """
    from quchemreport.visualization_engine import visu_mayavi
    # Folder of the report, checked before any computation (output.if_exists): a previous report
    # is not overwritten unless asked
    from quchemreport.execution_engine.output_folder import resolve_output_folder
    config.output.set_report_folder(resolve_output_folder(config.output.output_path,
                                                          config.output.molecule_designated_name,
                                                          config.output.if_exists))
    visu_mayavi.set_image_size(config.output.image_size)
    visu_mayavi.set_image_grid_reduction(config.output.image_grid_reduction,
                                         config.output.image_grid_reduction_sensitive)
    visu_mayavi.set_camera_views(config.output.camera_views)
    visu_mayavi.set_specular(config.output.specular)
    visu_mayavi.set_renderer(config.output.renderer, config.output.povray_executable,
                             config.resources.nproc or 20)
    # colours of the iso-surfaces, read by visu_mayavi and by the captions of generate_report
    from quchemreport.utility_services import parameters
    parameters.set_surface_colors(config.output.colors.as_dict())
    from quchemreport.visualization_engine import visu_plots
    visu_plots.set_spectrum_axis(config.output.spectrum_axis, config.output.spectrum_secondary_axis)
    from quchemreport.data_enrichment import TD2UVvis
    rng = config.output.spectrum_range
    if rng is not None:
        rng = [float(x) for x in visu_plots.to_cm(config.output.spectrum_axis, rng)]   # main unit -> cm-1
    TD2UVvis.set_user_range(rng)
    nto = config.output.include.excited_states.natural_transition_orbitals
    if nto.grid_step is not None or nto.nproc is not None:
        print("Note: natural_transition_orbitals.grid_step / nproc are ignored; the NTO images use "
              "the common grid with output.image_grid_reduction and resources.nproc.")

    # The log files are split into steps (<name>_step_<k>.log) in a temporary folder, read only
    # while parsing; it is removed at the end, also when a stage stops with an error. Before
    # 28/11/2026 it was never removed: 574 folders (2.0 GB) in /tmp on the login node (review
    # finding 1.7). A failure to remove it does not fail a finished report.
    with tempfile.TemporaryDirectory(prefix="quchemreport_", ignore_cleanup_errors=True) as tmpdirname:

        # Parses the logfiles
        print("Parsing input files...")
        list_logs_files, list_data_models  = process_logfile_list(config, log_storage_path=tmpdirname)

        if (len(list_data_models)) == 0:
            print("There is no valid data. Program will exit.")
            raise ValueError("No valid data detected in the provided log files.")
        print(len(list_data_models), "valid files detected.")

        # Check the quality of the data
        print('\nStarting conformity tests.')
        validated_data = conformity.tests(list_data_models, config)

        # Resolve which compute function to do based on the user-selection of outputs
        compute_flags = resolve_compute_flags(config)

        # Compute all data needed for the visualization and the generation of the report 
        computed_data: ComputedData = compute_data(list_data_models, validated_data, config, compute_flags)

        # Generate the visualizations based on the computed data
        generate_visualization(computed_data, config, compute_flags)

        # Generate the final report based on the computed data. The compilation mode is left
        # to generate_report: "clean" (pdflatex output hidden, .aux and .log removed) unless
        # logging.level is debug. "clean" was passed here until 28/11/2026, so that debug never
        # showed why a compilation failed (review finding 1.11).
        generate_report(computed_data, config)
    
    return
