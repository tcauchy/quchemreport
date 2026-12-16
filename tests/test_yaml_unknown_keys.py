"""Unknown keys of the YAML file are ignored with a warning (yaml_loader.report_unknown_keys).

Review finding 1.6 (docs/decisions/2026-11-28-full-review.md) and point 3b of the analysis by
Codex (02/12/2026): pydantic ignored them silently, so "spectrum_axes: nm" left the axis in
wavenumbers and "max_selected_state: 30" kept 15. Warning only, and a Note in debug for
output.include.NMR and camera_view, which every YAML file of 04/12/2026 has (Thomas Cauchy).
"""
import contextlib
import copy
import io

import pytest
import yaml

from quchemreport.config.yaml_loader import ConfigError, load_yaml_config, unknown_keys
from tests.helpers import WITHOUT_PICTURES, report_config, run_report

LOGS = [{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True},
        {"path": "gaussian/h2co/TD.log", "type": ["td"]}]


def load(tmp_path, change=None, level="info"):
    """(Config, console output) of example.yaml with the H2CO logs, changed by change(cfg)."""
    cfg = report_config(LOGS, **{"logging.level": level})
    if change:
        change(cfg)
    path = tmp_path / "report.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        config = load_yaml_config(str(path))
    return config, out.getvalue()


def test_example_yaml_gives_no_warning(tmp_path):
    _, out = load(tmp_path)
    assert "Warning" not in out and "Note" not in out


def stop_message(tmp_path, change):
    """Message of the ConfigError raised by an unknown key (review step 12.1, 06/12/2026: a stop;
    a warning from 04/12/2026, nothing before)."""
    with pytest.raises(ConfigError) as error:
        load(tmp_path, change)
    return str(error.value)


def test_misspelt_option_is_named_with_the_close_key(tmp_path):
    def change(cfg):
        cfg["output"]["spectrum_axes"] = "nm"
    text = stop_message(tmp_path, change)
    assert "has unknown keys" in text
    assert "  output.spectrum_axes (did you mean spectrum_axis?)" in text


def test_nested_and_logfile_keys(tmp_path):
    def change(cfg):
        cfg["output"]["include"]["excited_states"]["selection"]["max_selected_state"] = 30
        cfg["logfiles"][1]["refrence"] = True
        cfg["unknown_section"] = {"a": 1}
    out = stop_message(tmp_path, change)                          # all listed in one message
    assert ("output.include.excited_states.selection.max_selected_state" in out
            and "did you mean max_selected_states?" in out)
    assert "logfiles entry 2, refrence (did you mean reference?)" in out
    assert "\n  unknown_section\n" in out
    assert "unknown_section.a" not in out                        # not looked into


@pytest.mark.parametrize("level, note", [("info", False), ("debug", True)])
def test_older_documented_keys_give_a_note_in_debug_only(tmp_path, level, note):
    def change(cfg):
        cfg["camera_view"] = {"rotation": [0, 0, 0]}
    _, out = load(tmp_path, change, level)
    assert "Warning" not in out
    assert ("Note: output.include.NMR in" in out) is note
    assert ("Note: camera_view in" in out) is note


# Options validated but never read, removed on 06/12/2026 (review step 12): the 410 user YAML files
# scanned that day all had them, with these values
REMOVED_OPTIONS = {
    ("quality_control", "method_consistency"): "strict",
    ("output", "format"): "pdf",
    ("logging", "console"): True,
    ("resources", "memory"): 8,
    ("resources", "mayavi_headless"): True,
}


@pytest.mark.parametrize("level, note", [("info", False), ("debug", True)])
def test_removed_options_of_older_files_are_accepted(tmp_path, level, note):
    def change(cfg):
        for (section, key), value in REMOVED_OPTIONS.items():
            cfg.setdefault(section, {})[key] = value
        cfg["output"]["include"]["molecule"]["molecule_identification"] = ["formula"]
    _, out = load(tmp_path, change, level)
    assert "Warning" not in out
    assert out.count("Note: ") == (7 if note else 0)     # the six removed options and NMR
    for section, key in REMOVED_OPTIONS:
        assert (f"Note: {section}.{key} in" in out) is note
    assert ("Note: output.include.molecule.molecule_identification in" in out) is note


def test_colors_keys_are_still_refused(tmp_path):
    def change(cfg):
        cfg["output"]["colors"] = {"MO": {"postive": "red"}}
    with pytest.raises(ConfigError, match="postive"):
        load(tmp_path, change)


def test_unknown_keys_of_a_valid_config_are_none():
    cfg = copy.deepcopy(report_config(LOGS))
    del cfg["output"]["include"]["NMR"]
    assert unknown_keys(cfg) == []


def test_command_line_stops_on_an_unknown_key():
    report = run_report(LOGS[:1], **WITHOUT_PICTURES, **{"output.spectrum_axes": "nm"})
    assert report.returncode == 1, report.output[-2000:]
    assert "Error: The YAML file" in report.output and "output.spectrum_axes (did you mean" in report.output


def test_common_solver_is_read_as_program(tmp_path):
    """common_solver, the name of program until 07/12/2026 (audit point E4), which every user
    YAML file had: read the same way, with a Note in debug only."""
    def old_name(cfg):
        cfg["common_solver"] = cfg.pop("program")
    config, out = load(tmp_path, old_name)
    assert config.program == "gaussian" and "Note" not in out and "Warning" not in out
    _, out = load(tmp_path, old_name, level="debug")
    assert "common_solver in" in out and "read as program" in out


def test_common_solver_and_program_together_stop(tmp_path):
    def both(cfg):
        cfg["common_solver"] = "orca"
    text = stop_message(tmp_path, both)
    assert "has both common_solver and program" in text


def test_configuration_models_use_no_deprecated_pydantic_form():
    """The models of config.py load without a pydantic deprecation warning: an "after" model
    validator written as a class method (cls, values) gave PydanticDeprecatedSince212 until
    07/12/2026 and will be refused by pydantic 3 (audit point E4)."""
    import subprocess, sys
    run = subprocess.run([sys.executable, "-W", "error::DeprecationWarning", "-c", "import quchemreport.config.config"],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr[-500:]


@pytest.mark.parametrize("old, layout, warned", [("full", "full", False), ("si", "minimal", True),
                                                 ("SI", "minimal", True)])
def test_old_verbosity_is_read_as_layout(tmp_path, old, layout, warned):
    """output.verbosity, the name of output.layout until 10/12/2026 (point_layout/PLAN.md), read without
    time limit (~420 production files say full): full silently, si as minimal with a warning (its
    content now follows output.include)."""
    def old_key(cfg):
        cfg["output"]["verbosity"] = cfg["output"].pop("layout")
        cfg["output"]["verbosity"] = old
    config, out = load(tmp_path, old_key)
    assert config.output.layout == layout
    assert ("content of the report follows output.include" in out) is warned


def test_verbosity_and_layout_together_stop(tmp_path):
    def both(cfg):
        cfg["output"]["verbosity"] = "full"
    assert "has both output.verbosity and output.layout" in stop_message(tmp_path, both)


def test_old_verbosity_text_stops(tmp_path):
    """verbosity text, removed on 10/12/2026: the run stops before any computation (a ConfigError,
    exit status 1) and says what to write instead (another report silently would mislead)."""
    def text(cfg):
        cfg["output"]["verbosity"] = cfg["output"].pop("layout")
        cfg["output"]["verbosity"] = "text"
    message = stop_message(tmp_path, text)
    assert "text was removed on 10/12/2026" in message and "output.layout" in message and "output.include" in message


def test_empty_section_is_its_default_values(tmp_path):
    """"resources:" left empty by commenting out nproc, as example.yaml and the documentation allow, stopped with
    "Input should be a valid dictionary" (found on the installed version, 16/12/2026)."""
    def empty(cfg):
        cfg["resources"] = None
        cfg["output"]["colors"] = None
        cfg["output"]["isovalues"] = {"MO": None}
        cfg["output"]["include"]["excited_states"]["natural_transition_orbitals"] = None
    def absent(cfg):
        cfg.pop("resources", None)
        for key in ("colors", "isovalues"):
            cfg["output"].pop(key, None)
        cfg["output"]["include"]["excited_states"].pop("natural_transition_orbitals", None)
    assert load(tmp_path, empty)[0] == load(tmp_path, absent)[0]
    assert load(tmp_path, empty)[0].resources.nproc is None


def test_empty_required_section_still_stops(tmp_path):
    with pytest.raises(ConfigError, match="output"):
        load(tmp_path, lambda cfg: cfg.update(output=None))
