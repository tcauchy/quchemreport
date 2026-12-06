"""Unknown keys of the YAML file are ignored with a warning (YAML_loader.report_unknown_keys).

Review finding 1.6 (validation/revue_complete_20261128/JOURNAL.md) and point 3b of the analysis by
Codex (02/12/2026): pydantic ignored them silently, so "spectrum_axes: nm" left the axis in
wavenumbers and "max_selected_state: 30" kept 15. Warning only, and a Note in debug for
output.include.NMR and camera_view, which every YAML file of 04/12/2026 has (Thomas Cauchy).
"""
import contextlib
import copy
import io

import pytest
import yaml

from quchemreport.config.YAML_loader import ConfigError, load_yaml_config, unknown_keys
from tests.helpers import report_config, run_report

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


def test_misspelt_option_is_named_with_the_close_key(tmp_path):
    def change(cfg):
        cfg["output"]["spectrum_axes"] = "nm"
    config, out = load(tmp_path, change)
    assert "Warning: unknown key output.spectrum_axes in" in out
    assert "(did you mean spectrum_axis?)" in out
    assert config.output.spectrum_axis == "wavenumber"          # still ignored, as before


def test_nested_and_logfile_keys(tmp_path):
    def change(cfg):
        cfg["output"]["include"]["excited_states"]["selection"]["max_selected_state"] = 30
        cfg["logfiles"][1]["refrence"] = True
        cfg["unknown_section"] = {"a": 1}
    _, out = load(tmp_path, change)
    assert ("output.include.excited_states.selection.max_selected_state" in out
            and "did you mean max_selected_states?" in out)
    assert "logfiles entry 2, refrence" in out and "did you mean reference?" in out
    assert "Warning: unknown key unknown_section in" in out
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


def test_command_line_prints_the_warning():
    report = run_report(LOGS[:1], **{"output.verbosity": "text", "output.spectrum_axes": "nm"})
    assert report.returncode == 0, report.output[-2000:]
    assert "Warning: unknown key output.spectrum_axes" in report.output
