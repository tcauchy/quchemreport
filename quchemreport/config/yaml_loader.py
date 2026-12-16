"""Reading of the YAML configuration file."""

import difflib
import re
import typing

import yaml
from pydantic import BaseModel, ValidationError

from quchemreport.config.config import Config
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.utility_services import messages


class ConfigError(QuchemreportError):
    """The YAML file cannot be read or has a wrong option (a FileNotFoundError or a ValueError
    until 06/12/2026, review step 11)."""

# Keys of older YAML files that docs/configuration.md describes as ignored. They give a Note
# with logging.level debug only, not a warning: on 04/12/2026 the 404 quchemreport YAML files
# found (example.yaml, the M2 models, /home/lumomat) all had output.include.NMR, and 360 had
# camera_view (studies/2026-11-28-review/point_yaml_keys; Thomas Cauchy's decision).
#
# The options removed on 06/12/2026 (review step 12, Thomas Cauchy's decision) because they were
# validated but never read are accepted the same way: in the 410 user YAML files scanned that
# day (studies/2026-11-28-review/step_12/scan_unknown_keys.py), all had
# method_consistency, format, console, memory, mayavi_headless and molecule_identification.
LEGACY_KEYS = {
    "output.include.NMR": "accepted but not shown in the report yet",
    "camera_view": "ignored, the points of view are chosen from the geometry (output.camera_views)",
    "quality_control.method_consistency": "not used (a strict or lax comparison of the methods is planned)",
    "output.format": "not used, the report is a PDF (other formats are planned)",
    "output.include.molecule.molecule_identification": "not used, the identification table is always shown",
    "logging.console": "not used, the messages always go to the terminal",
    "resources.memory": "not used (a memory limit is planned)",
    "resources.mayavi_headless": "not used, the pictures are always drawn off screen",
}


# Keys renamed (audit point E4, Thomas Cauchy's decision of 07/12/2026): the old key is read as
# the new one, with a Note in debug only, as for LEGACY_KEYS (every user YAML file has
# common_solver: a warning at each run would hide the useful ones). common_solver -> program:
# it is the quantum chemistry program of the logs; "solver" read as a numerical solver or as
# the solvent.
RENAMED_KEYS = {"common_solver": "program"}


# output.verbosity (full | si | text), the name of output.layout until 10/12/2026 (Thomas Cauchy,
# studies/2026-12-06-audits/point_layout/PLAN.md): read without time limit, the ~420 production YAML
# files say "verbosity: full". si left out content until then (MEP, population analysis, CDFT
# indices, Fukui pictures, Jablonski diagram, mass and InChI); its reports now show what
# output.include asks, hence a warning. text was removed: older than output.include, it computed every
# grid, drew 28 pictures for 2 shown (H2CO) and hid Lambda, d_CT and q_CT; a file that asks for it
# stops with what to write instead, rather than getting another report silently.
OLD_VERBOSITY = {"full": "full", "si": "minimal"}
TEXT_REMOVED = ("output.verbosity text was removed on 10/12/2026: write output.layout full or minimal, and set "
                "the picture options of output.include to false (MO_diagrams, MEP_maps, fukui_functions, "
                "electron_density_difference) for a report without pictures.")


def read_old_verbosity(config_dict: dict, path: str, debug: bool) -> None:
    """Read output.verbosity as output.layout, in place (OLD_VERBOSITY).

    Raises
    ------
    ConfigError
        Both keys, verbosity text, or an unknown value.
    """
    output = config_dict.get("output")
    if not isinstance(output, dict) or "verbosity" not in output:
        return
    if "layout" in output:
        raise ConfigError(f"The YAML file {path} has both output.verbosity and output.layout: keep only layout "
                          "(verbosity is its name before 10/12/2026).")
    value = str(output.pop("verbosity")).lower()
    if value == "text":
        raise ConfigError(f"{path}: {TEXT_REMOVED}")
    if value not in OLD_VERBOSITY:
        raise ConfigError(f"{path}: output.verbosity (now output.layout) must be full or minimal, not '{value}'.")
    output["layout"] = OLD_VERBOSITY[value]
    if value == "si":
        messages.warning(f"output.verbosity si in {path} is read as output.layout minimal: since 10/12/2026 the "
                         "content of the report follows output.include only (si left out the MEP, population "
                         "analysis, CDFT indices, Fukui pictures, Jablonski diagram, mass and InChI).")
    elif debug:
        messages.note(f"output.verbosity in {path}: read as output.layout (its name since 10/12/2026).")


def rename_old_keys(config_dict: dict, path: str) -> None:
    """Read the renamed top-level keys (RENAMED_KEYS) and output.verbosity (read_old_verbosity) under
    their new name, in place.

    Raises
    ------
    ConfigError
        The file has both the old and the new key.
    """
    logging = config_dict.get("logging")
    debug = isinstance(logging, dict) and logging.get("level") == "debug"
    for old, new in RENAMED_KEYS.items():
        if old not in config_dict:
            continue
        if new in config_dict:
            raise ConfigError(f"The YAML file {path} has both {old} and {new}: keep only {new} "
                              f"({old} is its name before 07/12/2026).")
        config_dict[new] = config_dict.pop(old)
        if debug:
            messages.note(f"{old} in {path}: read as {new} (its name since 07/12/2026).")
    read_old_verbosity(config_dict, path, debug)


def _model_in(annotation) -> type[BaseModel] | None:
    """The pydantic model of a field annotation (X, Optional[X], List[X]...), or None."""
    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return annotation
    for arg in typing.get_args(annotation):
        model = _model_in(arg)
        if model is not None:
            return model
    return None


def drop_empty_sections(data, model: type[BaseModel] = Config) -> None:
    """Remove, in place, the optional sections left empty ("resources:" with nothing under it, None once read):
    they then take their default values, as when the section is absent. An empty required section still stops.

    Why (16/12/2026): the documentation says that resources.nproc can be left out; commenting out that line of
    example.yaml, the only one of its section, stopped with "resources: Input should be a valid dictionary"."""
    if not isinstance(data, dict):
        return
    for name, field in model.model_fields.items():
        section = field.annotation
        if name not in data or not (isinstance(section, type) and issubclass(section, BaseModel)):
            continue
        if data[name] is None and not field.is_required():
            del data[name]
        else:
            drop_empty_sections(data.get(name), section)


def unknown_keys(data, model: type[BaseModel] = Config, path: str = "") -> list[tuple[str, str | None]]:
    """Keys of a YAML mapping that no field of the configuration models knows.

    pydantic ignores them (its default), so a misspelt option keeps its default value without a
    message: ``spectrum_axes: nm`` left the axis in wavenumbers (review finding 1.6, Codex
    02/12/2026). The models that refuse unknown keys themselves (``extra="forbid"``: Colors,
    SurfaceColors) are left to pydantic, which stops with an error.

    Parameters
    ----------
    data : object
        The YAML content (a mapping at the top level).
    model : pydantic model class, optional
        Model of ``data``, Config by default.
    path : str, optional
        Path of ``data``, written as option_path writes it (``logfiles entry 3`` for the third
        entry of a list: counted from 1, as in the messages of the validation errors; until
        06/12/2026, review step 11.2, it was ``logfiles[2]``, counted from 0).

    Returns
    -------
    list of (str, str or None)
        Dotted path of each unknown key, and the closest known key of the same level, if any.
    """
    if not isinstance(data, dict) or model.model_config.get("extra") == "forbid":
        return []
    fields = {(field.alias or name): field for name, field in model.model_fields.items()}
    found = []
    for key, value in data.items():
        where = (f"{path}, {key}" if re.search(r" entry \d+$", path) else f"{path}.{key}") if path else str(key)
        if key not in fields:
            close = difflib.get_close_matches(str(key), list(fields), n=1)
            found.append((where, close[0] if close else None))
            continue
        sub = _model_in(fields[key].annotation)
        if sub is None:
            continue
        if isinstance(value, list):
            for i, item in enumerate(value):
                found += unknown_keys(item, sub, f"{where} entry {i + 1}")
        else:
            found += unknown_keys(value, sub, where)
    return found


def report_unknown_keys(config_dict, path: str) -> None:
    """Stop on the unknown keys of the YAML file, all listed with the closest known key; the
    documented keys of older files (LEGACY_KEYS) are accepted, with a Note in debug only.

    Why a stop (review step 12.1, Thomas Cauchy's decision of 06/12/2026): a misspelt option
    (``spectrum_axes: nm``) silently kept its default until 04/12/2026, then gave a warning
    (49c89b7), which a student running a Slurm job does not see in the .err file. The 410 user
    YAML files scanned that day have no unknown key other than the legacy ones: none stops.

    Parameters
    ----------
    config_dict : object
        The YAML content.
    path : str
        Path of the YAML file, for the messages.

    Raises
    ------
    ConfigError
        At least one key is unknown.
    """
    logging = config_dict.get("logging") if isinstance(config_dict, dict) else None
    debug = isinstance(logging, dict) and logging.get("level") == "debug"
    unknown = []
    for where, close in unknown_keys(config_dict):
        if where in LEGACY_KEYS:
            if debug:
                messages.note(f"{where} in {path}: {LEGACY_KEYS[where]}.")
            continue
        unknown.append(f"  {where}" + (f" (did you mean {close}?)" if close else ""))
    if unknown:
        raise ConfigError(f"The YAML file {path} has unknown keys (misspelt, or misplaced in the "
                          "sections):\n" + "\n".join(unknown) + "\n"
                          "The options and their places are described in docs/configuration.md.")

def option_path(loc: tuple) -> str:
    """Name of an option from the location of a pydantic error, for the user: ("output",
    "verbosity") gives "output.verbosity", ("logfiles", 2, "type") gives "logfiles entry 3, type"
    (the entries counted from 1, as a chemist counts the log files of the YAML file, not from 0
    as pydantic does)."""
    text, previous = "", None
    for part in loc:
        if isinstance(part, int):
            text += f" entry {part + 1}"
        else:
            text += str(part) if previous is None else (f", {part}" if isinstance(previous, int) else f".{part}")
        previous = part
    return text


def load_yaml_config(path: str) -> Config:
    """Read the YAML configuration file and validate it.

    Parameters
    ----------
    path : str
        Path of the YAML file.

    Returns
    -------
    Config

    Raises
    ------
    ConfigError
        The file does not exist, is not valid YAML, or an option is wrong (the message lists
        the options).

    An unknown key stops too (report_unknown_keys), except the keys of older files; a renamed
    key is read under its new name (rename_old_keys); an optional section left empty takes its default
    values (drop_empty_sections).
    """
    try:
        with open(path, "r") as f:
            config_dict = yaml.safe_load(f)
    except FileNotFoundError:
        raise ConfigError(f"The YAML file {path} does not exist (a relative path starts from the folder "
                          "where the command is run).") from None
    except yaml.YAMLError as e:
        raise ConfigError(f"The file {path} is not valid YAML (check the indentation and the colons "
                          f"near the line given): {e}") from None
    # An empty file gave "argument after ** must be a mapping, not NoneType" until 06/12/2026
    if not isinstance(config_dict, dict):
        raise ConfigError(f"The YAML file {path} is empty or is not a list of options (key: value).")

    rename_old_keys(config_dict, path)
    report_unknown_keys(config_dict, path)
    drop_empty_sections(config_dict)
    try:
        return Config(**config_dict)
    except ValidationError as e:
        # One line per wrong option, as a dotted path (output.include.MEP_maps, logfiles[2].type);
        # until 06/12/2026 a single line "Validation Error | ('output', 'verbosity'): Value error, ..."
        lines = [f"  {option_path(err['loc'])}: {err['msg'].removeprefix('Value error, ')}"
                 for err in e.errors()]
        raise ConfigError(f"The YAML file {path} has wrong options:\n" + "\n".join(lines) + "\n"
                          "The options and their allowed values are described in docs/configuration.md.") from None
