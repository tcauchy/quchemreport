"""The defaults of the YAML options and the thresholds shared by several modules are written
once, in utility_services/parameters.py (review step 3c, 29/11/2026): before, the FWHM of the
spectra, the selection of the states, the number of threads, the image size, the
intersystem-crossing window and the chirality threshold were each repeated in two to four
modules, so that changing one left the others behind.
"""

import inspect

from quchemreport.config import config
from quchemreport.data_enrichment import state_selection
from quchemreport.utility_services import parameters


def test_yaml_defaults_come_from_parameters():
    output = config.Output.model_fields
    assert output["spectrum_fwhm"].default == parameters.SPECTRUM_FWHM
    assert output["image_size"].default == parameters.IMAGE_SIZE
    selection = config.ExcitedStatesSelection.model_fields
    assert selection["band_share"].default == parameters.SELECTION_BAND_SHARE
    assert selection["max_selected_states"].default == parameters.SELECTION_MAX_STATES


def test_selection_defaults_come_from_parameters():
    defaults = inspect.signature(state_selection.relevant_states).parameters
    assert defaults["fwhm"].default == parameters.SPECTRUM_FWHM
    assert defaults["band_share"].default == parameters.SELECTION_BAND_SHARE
    assert defaults["max_selected"].default == parameters.SELECTION_MAX_STATES


def test_former_duplicates_removed():
    """The former copies do not come back under their old names."""
    from quchemreport.data_enrichment import chiroptics
    from quchemreport.visualization_engine import spectrum_plots
    for module, name in ((state_selection, "SOC_WINDOW_EV"), (state_selection, "ROT_NOISE"),
                         (state_selection, "GRID_STEP"), (spectrum_plots, "ISC_WINDOW"),
                         (parameters, "FWHM"), (parameters, "img_width"), (parameters, "img_height")):
        assert not hasattr(module, name), f"{module.__name__}.{name}"
    # chiroptics imports the threshold from parameters (one object, not a second value)
    assert chiroptics.CHIRAL_ROTATORY_STRENGTH is parameters.CHIRAL_ROTATORY_STRENGTH
