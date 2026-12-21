"""Models of the YAML configuration file (pydantic).

One class per section of the YAML file (see example.yaml for a commented example): Config is the
whole file, LogFile an entry of ``logfiles``, Output the ``output`` section and OutputInclude its
``include`` subsection, which selects the parts of the report. The validators check the values
when the Config object is built (yaml_loader.load_yaml_config): a wrong value stops the program
before any log file is read, with a message naming the option.
"""

import re

from pydantic import BaseModel, ConfigDict, Field, PrivateAttr, field_validator, model_validator
from typing import List, Optional, Tuple, Union
from pathlib import Path
import os

from quchemreport.utility_services import parameters
from quchemreport.utility_services.spectrum_units import unit_name
from quchemreport.utility_services import messages

# Programs whose log files cclib reads (YAML key ``program``; ``common_solver`` until 07/12/2026)
SUPPORTED_PROGRAMS = {
    "adf", "dalton", "firefly", "gamess", "gamess-uk", "gaussian",
    "jaguar", "molcas", "molpro", "mopac", "nbo", "nwchem",
    "orca", "psi4", "q-chem", "turbomole"
}
# The programs whose logs are tested (tests/data, snapshots): Gaussian 09 and ORCA 6.1. The others of
# SUPPORTED_PROGRAMS are read by cclib but nothing checks what QuChemReport does with their logs
# (splitting of multi-step files, amplitudes, populations): a warning and a mention in the computational
# details say so (option a of Thomas Cauchy, 08/12/2026, audit point D1).
TESTED_PROGRAMS = {"gaussian", "orca"}

# td_es, sp_es (17/12/2026, audit finding F-SCI-6): excited states, and ground state, computed at the optimized geometry of
# an excited state (data_enrichment.relaxed_states)
ALLOWED_CALCULATION_TYPES = {"sp", "opt", "opt_es", "freq", "freq_es", "td", "td_es", "sp_es", "nmr"}

class LogFile(BaseModel):
    """One entry of ``logfiles``: a log file, the types of its calculations and its role.

    ``type`` is a type or a list of types among ALLOWED_CALCULATION_TYPES (a log file with
    several steps, e.g. an optimization followed by frequencies, has a list); ``reference``
    marks the log used as reference (at most one; none: Config.choose_reference); ``excited_state_number`` is required for
    optimized excited states (types ending in ``_es``, except ``sp_es``) and forbidden otherwise.
    """
    path: Path
    type: List[str] # Single string accepted but converted into a list
    reference: Optional[bool] = False
    excited_state_number: Optional[int] = None

    @field_validator("path")
    def check_file_exists(cls, v: Path) -> Path:
        """Refuse a log file that does not exist."""
        if not v.is_file():
            # ValueError, not FileNotFoundError: pydantic turns only ValueError and AssertionError into
            # a validation error listed with the other wrong options; the FileNotFoundError went through
            # (review step 11, 06/12/2026)
            raise ValueError(f"the log file {v} does not exist (a relative path starts from the folder "
                             "where the command is run)")
        return v

    @field_validator("type", mode="before")
    def validate_type_values(cls, v) -> List[str]:
        """Accept a type or a list of types, all in ALLOWED_CALCULATION_TYPES."""
        if isinstance(v, str):
            v = [v]
        elif not isinstance(v, list):
            # ValueError, not TypeError: only a ValueError is listed by pydantic with the other wrong
            # options (a TypeError went through until 06/12/2026, review step 11)
            raise ValueError(f"type must be a type or a list of types, not {v!r}")
        
        if not v:
            raise ValueError("type must not be empty")

        invalid_types = [t for t in v if t not in ALLOWED_CALCULATION_TYPES]
        if invalid_types:
            raise ValueError(f"type contains invalid values: {invalid_types}. Allowed: {ALLOWED_CALCULATION_TYPES}")
        return v

    @model_validator(mode="after")
    def check_excited_state_number(self) -> "LogFile":
        """Require a positive excited_state_number for the _es types only."""
        types = [self.type] if isinstance(self.type, str) else self.type or []
        has_ES_type = any("_es" in t and t != "sp_es" for t in types)     # sp_es: a ground state

        if has_ES_type:
            if self.excited_state_number is None:
                raise ValueError("excited_state_number must be set when a type contains '_es' (except sp_es)")
            if self.excited_state_number <= 0:
                raise ValueError("excited_state_number must be > 0")
        else:
            if self.excited_state_number is not None:
                raise ValueError("excited_state_number should only be set if type contains '_es' (except sp_es)")
        return self

class QualityChecks(BaseModel):
    """``quality_control.checks``: conformity tests to run (quality_check_engine.conformity)."""
    formula: bool = True
    theory: bool = True
    nuclear_repulsion: bool = True
    charge: bool = True
    multiplicity: bool = True
    ground_state_optimization: bool = True
    # Same implicit solvent (or gas phase) for all the log files; false accepts a mixture with a
    # warning (conformity.check_solvent). Added 04/12/2026, true by default (Thomas Cauchy):
    # mixing changes the CDFT indices and Fukui functions more than the solvent itself does,
    # see docs/decisions/2026-12-04-solvent-consistency.md.
    solvent: bool = True
    # Same program version for all the log files; true stops, false (default) warns with the
    # version of each log (conformity.check_program_version). Added 12/12/2026 (Thomas Cauchy) with
    # ORCA 7.0 beside 6.1 on the cluster: the acetone reports of both versions agree within noise
    # except the spin-orbit couplings (studies/2026-11-27-calibrations/orca7/FINDINGS.md), so a warning only.
    program_version: bool = False

class QualityControl(BaseModel):
    """``quality_control`` section: the conformity tests to run. ``method_consistency`` (strict
    or lax), validated but never read, was removed on 06/12/2026 (review step 12): an older file
    that has it is accepted (yaml_loader.LEGACY_KEYS); a strict or lax comparison is planned
    (docs/roadmap.md)."""
    checks: QualityChecks


class MoleculeInclude(BaseModel):
    """``output.include.molecule``: molecule picture and atomic coordinates. The identification
    table (formula, charge, multiplicity, mass, InChI...) is always shown: the list of tags
    ``molecule_identification`` chose nothing (every value was shown when it was not empty) and
    was removed on 06/12/2026 (review step 12, Thomas Cauchy's decision: the table is short);
    an older file that has it is accepted (yaml_loader.LEGACY_KEYS)."""
    molecule_representation: bool
    atomic_coordinates: bool
    # Picture of the ground-state dipole moment of the reference beside the topology picture
    # (Thomas Cauchy's decision of 06/12/2026: optional, off by default; drawn with the convention
    # of output.dipole_convention). It replaces the ground-state arrow of the removed DIP pictures.
    ground_state_dipole: bool = False


class WavefunctionMOAnalysis(BaseModel):
    """``output.include.wavefunction.MO_analysis``: orbitals to show (``homo-1``, ``lumo+2``...),
    their energies and their pictures.
    """
    MO_list: List[str]
    energies: bool
    MO_diagrams: bool
    
    @model_validator(mode="after")
    def check_mo_list_if_needed(self) -> "WavefunctionMOAnalysis":
        """Require MO_list when energies or pictures are asked."""
        if (self.energies or self.MO_diagrams) and (not self.MO_list or len(self.MO_list) == 0):
            raise ValueError("MO_list must not be empty when energies or MO_diagrams is True")
        return self


class WavefunctionInclude(BaseModel):
    """``output.include.wavefunction``: orbitals, MEP map and population analysis."""
    MO_analysis: WavefunctionMOAnalysis
    MEP_maps: bool
    population_analysis: bool


class FrequenciesInclude(BaseModel):
    """``output.include.frequencies``: thermochemistry and IR spectrum, and the optional frequency scale
    factors chosen by the user (audit finding F-SCI-5, 18/12/2026): one for the thermochemistry (zero-point
    energy, thermal energy, enthalpy, entropy, free energy) and one for the IR wavenumbers, as the literature
    gives separate factors for the zero-point energy and the fundamentals of a method and basis set. The report
    shows the scaled values beside those of the program and says that the factor was given by the user: where
    it comes from is not checked."""
    thermo_data: bool
    IR_spectrum: bool
    thermochemistry_scale_factor: Optional[float] = Field(default=None, gt=0.5, lt=1.5)
    IR_scale_factor: Optional[float] = Field(default=None, gt=0.5, lt=1.5)


class ReactivityInclude(BaseModel):
    """``output.include.reactivity``: conceptual DFT indices and Fukui functions (they need the
    single points of the cation and anion at the reference geometry).

    - ``CDFT_indices``: what needs no grid, from the energies and atomic charges of the three
      logs: global indices (A, I, electronegativity, hardness, electrophilicity, DeltaN) and
      condensed Fukui functions (Mulliken and Hirshfeld tables);
    - ``fukui_functions``: the 3D Fukui functions and dual descriptor, densities of the ions
      on the grid (the costly part); it switches ``CDFT_indices`` on.
    """
    CDFT_indices: bool
    fukui_functions: bool

    @model_validator(mode="after")
    def fukui_functions_include_cdft_indices(self) -> "ReactivityInclude":
        """``fukui_functions: true`` sets ``CDFT_indices`` to true, with a Note.

        Why (review finding 1.8, Thomas Cauchy's decision of 04/12/2026): the condensed Fukui
        tables were shown under fukui_functions but computed under CDFT_indices only, so
        ``CDFT_indices: false, fukui_functions: true`` gave the 3D pictures without the tables
        and without a message. The two options are now split by cost: the indices and condensed
        values use the same single points as the 3D functions and need no grid, so asking for
        the 3D functions costs nothing more for them. Done here, on the configuration, so that
        the computation (compute_flags) and the report read the same value.
        """
        if self.fukui_functions and not self.CDFT_indices:
            messages.note("output.include.reactivity.CDFT_indices set to true because "
                  "fukui_functions is true (same single points, no grid: global indices and "
                  "condensed Fukui functions).")
            self.CDFT_indices = True
        return self


class ExcitedStatesSelection(BaseModel):
    """``output.include.excited_states.selection``: excited states shown in the tables and
    pictures (density differences, NTO, transition densities and dipoles):

    - ``relevant`` (default): the lowest states of each multiplicity, the states that make the
      bands of the absorption and CD spectra, the triplets coupled to S1 (spin-orbit), and the
      ``states`` asked for, at most ``max_selected_states`` (data_enrichment.state_selection);
    - ``dominant_only``: the former rule, kept for old YAML files (first five states, plus
      f > 0.1 or |R| > 10);
    - ``first_n``: the first ``first_n`` states; ``all_states``: every state.
    """
    mode: str = "relevant"
    first_n: Optional[int] = None
    # mode relevant: smallest maximum of a band, as a share of the largest maximum of the same
    # spectrum, and largest number of states kept (values and reasons: parameters.py)
    band_share: float = Field(default=parameters.SELECTION_BAND_SHARE, gt=0, lt=1)
    max_selected_states: int = Field(default=parameters.SELECTION_MAX_STATES, ge=1)
    # mode relevant: states always kept, by name (S4, T2) or number in the log (4)
    states: List[str] = Field(default_factory=list)

    @field_validator("mode")
    def mode_must_be_valid(cls, v: str) -> str:
        """Accept relevant, dominant_only, first_n or all_states."""
        allowed = {"relevant", "dominant_only", "first_n", "all_states"}
        if v not in allowed:
            raise ValueError(f"mode must be one of {allowed}. Not '{v}' .")
        return v

    @field_validator("states", mode="before")
    def states_as_names(cls, v):
        """S4, T2 or a state number; numbers given as integers are accepted."""
        if v is None:
            return []
        names = [str(x).strip() for x in v]
        for name in names:
            if not re.fullmatch(r"([SDTQP]\d+|\d+)", name, flags=re.IGNORECASE):
                raise ValueError(f"selection.states: '{name}' is not a state name (S4, T2) or number.")
        return names

    @model_validator(mode="after")
    def check_first_n_if_needed(self) -> "ExcitedStatesSelection":
        """Require a positive first_n in mode first_n."""
        if self.mode == "first_n":
            if self.first_n is None:
                raise ValueError("first_n must be set when mode is 'first_n'")
            if self.first_n <= 0:
                raise ValueError("first_n must be a positive integer")
        return self


class NTOInclude(BaseModel):
    """``output.include.excited_states.natural_transition_orbitals``: NTO pairs of the selected
    states (data_enrichment.nto). ``grid_step`` and ``nproc`` are kept for old YAML files
    but ignored: the NTO pictures use the common grid and resources.nproc.
    """
    enabled: bool = False
    max_pairs: int = Field(default=2, ge=1, le=20)
    min_weight: float = Field(default=0.01, ge=0, le=1)
    # Deprecated, ignored: the NTO images use the common grid (with
    # output.image_grid_reduction) and resources.nproc.
    grid_step: Optional[float] = Field(default=None, gt=0)
    nproc: Optional[int] = Field(default=None, ge=1)


class ExcitedStatesInclude(BaseModel):
    """``output.include.excited_states``: transitions, absorption and CD spectra, electron
    density differences and NTO of the vertical excited states (type td).
    """
    selection: ExcitedStatesSelection
    transitions: bool
    absorption_spectrum: bool
    CD_spectrum: bool
    electron_density_difference: bool
    natural_transition_orbitals: NTOInclude = Field(default_factory=NTOInclude)
    
    # Instance method like the other "after" validators: written as a class method (cls, values)
    # until 07/12/2026, which pydantic 2.12 deprecates and pydantic 3 will refuse (audit point E4).
    @model_validator(mode="after")
    def selection_required_if_transitions_or_edd(self) -> "ExcitedStatesInclude":
        """Require a selection for transitions or EDD."""
        if (self.transitions or self.electron_density_difference) and not self.selection:
            raise ValueError(
                "A selection mode must be provided when transitions or "
                "electron_density_difference is enabled."
            )
        return self


class OptimizedExcitedStatesInclude(BaseModel):
    """``output.include.optimized_excited_states``: emission and CPL spectra, transitions and
    density differences of the optimized excited states (types opt_es, freq_es).
    """
    transitions: bool
    emission_spectrum: bool
    CPL_spectrum: bool
    electron_density_difference: bool


class NMRShifts(BaseModel):
    """NMR chemical shifts options (the NMR section of the report is not implemented)."""
    enabled: bool
    elements: List[str]


class NMRCouplings(BaseModel):
    """NMR coupling options (the NMR section of the report is not implemented)."""
    enabled: bool
    elements: List[str]


class NMRInclude(BaseModel):
    """``output.include.NMR`` (not read yet: the NMR section is not implemented)."""
    NMR_shifts: NMRShifts
    NMR_couplings: NMRCouplings

class OutputInclude(BaseModel):
    """``output.include``: the parts of the report. Each option also decides which computations
    are run (data_enrichment.compute_flags).
    """
    molecule: MoleculeInclude
    computational_details: bool
    wavefunction: WavefunctionInclude
    frequencies: FrequenciesInclude
    reactivity: ReactivityInclude
    excited_states: ExcitedStatesInclude
    optimized_excited_states: OptimizedExcitedStatesInclude
    # TODO : TO IMPLEMENT : NMR output is yet to be implemented
    # NMR: NMRInclude

class SurfaceColors(BaseModel):
    """Colours of the positive and negative parts of one kind of iso-surface (``output.colors.MO``,
    ``EDD``, ``fukui``, ``NTO`` or ``transition_density``), each "#RRGGBB", a colour name ("teal", "lightpink": the CSS
    names known to matplotlib) or [r, g, b] in 0-1; omitted: the default
    (utility_services.parameters.DEFAULT_SURFACE_COLORS). The captions name the colours:
    <sign>_name if given, else the word of the colour, else a name made from its value
    (parameters.color_name). Unknown keys are refused, so that a misspelt "postive" does not
    leave the default colour silently.
    """
    model_config = ConfigDict(extra="forbid")
    positive: Optional[Tuple[float, float, float]] = None
    negative: Optional[Tuple[float, float, float]] = None
    positive_name: Optional[str] = None
    negative_name: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def name_from_word(cls, values):
        """A colour given by a word names itself in the captions ("xkcd:" or "tab:" removed)."""
        if isinstance(values, dict):
            values = dict(values)
            for sign in ("positive", "negative"):
                v = values.get(sign)
                if isinstance(v, str) and not v.startswith("#") and not values.get(sign + "_name"):
                    values[sign + "_name"] = v.split(":")[-1]
        return values

    @field_validator("positive", "negative", mode="before")
    @classmethod
    def parse_color(cls, v):
        """(r, g, b) in 0-1 of "#RRGGBB", a colour name or [r, g, b]."""
        if v is None:
            return v
        from matplotlib.colors import to_rgb
        if isinstance(v, (list, tuple)) and (len(v) != 3 or not all(
                isinstance(x, (int, float)) and not isinstance(x, bool) and 0 <= x <= 1 for x in v)):
            raise ValueError(f"A colour list must be [r, g, b] with values in 0-1. Not {v} .")
        try:
            return tuple(float(x) for x in to_rgb(v))
        except (ValueError, TypeError):
            raise ValueError(f"Unknown colour '{v}': give \"#RRGGBB\", a colour name (e.g. teal) "
                             "or [r, g, b] in 0-1.")


class Colors(BaseModel):
    """``output.colors`` section: colours of the iso-surfaces of the 3D pictures (see
    SurfaceColors and docs/configuration.md)."""
    model_config = ConfigDict(extra="forbid")
    MO: SurfaceColors = Field(default_factory=SurfaceColors)
    EDD: SurfaceColors = Field(default_factory=SurfaceColors)
    fukui: SurfaceColors = Field(default_factory=SurfaceColors)
    NTO: SurfaceColors = Field(default_factory=SurfaceColors)
    transition_density: SurfaceColors = Field(default_factory=SurfaceColors)

    def as_dict(self):
        """kind -> sign -> ((r, g, b) or None, name or None), for settings.surface_colors."""
        return {kind: {sign: (getattr(c, sign), getattr(c, sign + "_name"))
                       for sign in ("positive", "negative")}
                for kind, c in ((k, getattr(self, k)) for k in ("MO", "EDD", "fukui", "NTO", "transition_density"))}


class IsovalueSettings(BaseModel):
    """Iso-value rule of one kind of iso-surface (``output.isovalues.MO``, ``NTO``, ``EDD``,
    ``transition_density`` or ``fukui``, the dual descriptor following ``fukui``): the fixed
    iso-value (atomic units: bohr^-3/2 for MO and NTO, e/bohr^3 for the others) and the bounds,
    in %, of the share of psi^2 (orbitals) or |f| (densities) that the surfaces may enclose
    with it; beyond, the iso-value enclosing the bound (data_enrichment.isovalues). Omitted:
    the default (parameters.DEFAULT_ISOVALUES). min_share 0 and max_share 100 keep the fixed
    value for every picture, e.g. to compare a series of molecules. Unknown keys are refused.
    """
    model_config = ConfigDict(extra="forbid")
    value: Optional[float] = Field(default=None, gt=0)
    min_share: Optional[float] = Field(default=None, ge=0, le=100)
    max_share: Optional[float] = Field(default=None, ge=0, le=100)


class Isovalues(BaseModel):
    """``output.isovalues`` section: iso-values of the 3D pictures (see IsovalueSettings and
    docs/configuration.md)."""
    model_config = ConfigDict(extra="forbid")
    MO: IsovalueSettings = Field(default_factory=IsovalueSettings)
    NTO: IsovalueSettings = Field(default_factory=IsovalueSettings)
    EDD: IsovalueSettings = Field(default_factory=IsovalueSettings)
    transition_density: IsovalueSettings = Field(default_factory=IsovalueSettings)
    fukui: IsovalueSettings = Field(default_factory=IsovalueSettings)

    def as_dict(self):
        """kind -> {"value", "min_share", "max_share"} (shares as fractions, None when omitted),
        for settings.isovalue_rules."""
        return {kind: {"value": rule.value,
                       "min_share": None if rule.min_share is None else rule.min_share / 100,
                       "max_share": None if rule.max_share is None else rule.max_share / 100}
                for kind, rule in ((k, getattr(self, k)) for k in parameters.DEFAULT_ISOVALUES)}

    @model_validator(mode="after")
    def bounds_in_order(self):
        """min_share <= max_share once the defaults fill the omitted bounds."""
        for kind, rule in self.as_dict().items():
            _, low, high = parameters.DEFAULT_ISOVALUES[kind]
            low = low if rule["min_share"] is None else rule["min_share"]
            high = high if rule["max_share"] is None else rule["max_share"]
            if low > high:
                raise ValueError(f"output.isovalues.{kind}: min_share ({100 * low:g}) is above "
                                 f"max_share ({100 * high:g}).")
        return self


class Output(BaseModel):
    """``output`` section: output folder and molecule name, layout of the report (full or minimal),
    size of the 3D pictures and grid reduction used to draw them, spectra,
    camera views and colours of the iso-surfaces.
    """
    output_path: str
    # folder chosen at launch (report_folder); not read from the YAML file
    _report_folder: Optional[str] = PrivateAttr(default=None)
    # Folder <output_path>/<molecule_designated_name> already holding a report: ask (in a
    # terminal; without one, stop), new (<name>_2...), overwrite (the files of quchemreport are
    # deleted first) or stop. See execution_engine/output_folder.py.
    if_exists: str = "ask"
    molecule_designated_name: str
    # Every number of the report in <name>_results.json beside the PDF (report_generator.export_json;
    # audit point B2, the maintainer's decision of 08/12/2026: written by default)
    export_json: bool = True
    # output.format (html, markdown or pdf: always a PDF) was removed on 06/12/2026 (review step
    # 12); an older file that has it is accepted (yaml_loader.LEGACY_KEYS); other formats are
    # planned (docs/roadmap.md)
    # Form of the report, not its content (which follows output.include): full (title page, headers,
    # full hashes in the provenance) or minimal (plain title, easy to convert to a word processor for
    # supporting information). Named verbosity (full | si | text) until 10/12/2026, when it also left out
    # content (Thomas Cauchy, studies/2026-12-06-audits/point_layout/PLAN.md); the old key is read by
    # yaml_loader.read_old_verbosity.
    layout: str = "full"
    include: OutputInclude
    # Side of the (square) 3D images in pixels: 1200 px = 360 dpi in an 8.5 cm column,
    # 2000 px = 600 dpi. Larger images cost more rendering time.
    image_size: int = Field(default=parameters.IMAGE_SIZE, ge=200, le=8000)
    # The 3D images are drawn on every k-th point of the computation grid (k = 2:
    # 0.075 -> 0.15 bohr). Numerical results (MEP, Fukui, CT indices) keep the full grid.
    # Smooth surfaces: MO, MEP, NTO.
    image_grid_reduction: int = Field(default=2, ge=1, le=10)
    # Sensitive surfaces (density differences): EDD, transition density, Fukui functions, dual descriptor.
    image_grid_reduction_sensitive: int = Field(default=1, ge=1, le=10)
    # Main axis of the UV-visible, CD, emission and phosphorescence spectra: wavenumber (or
    # cm-1), energy (or eV), both linear in energy, or wavelength (or nm, as most experimental
    # spectra).
    spectrum_axis: str = "wavenumber"
    # Direction of the dipole arrows of the pictures (output.include.molecule.ground_state_dipole):
    # physics (default: from the negative to the positive end, the vector printed by the
    # programs) or chemistry (from the positive to the negative end). Thomas Cauchy's decision of
    # 06/12/2026; the caption says which one.
    dipole_convention: str = "physics"
    # Full width at half maximum of the Gaussian bands of the spectra (cm-1): absorption, CD,
    # emission, CPL, phosphorescence, and the bands of the selection of the excited states
    # (selection.mode relevant), so that the bands selected are those seen.
    spectrum_fwhm: float = Field(default=parameters.SPECTRUM_FWHM, gt=0, le=20000)
    # Unit of the top axis of the spectra: auto (nm, or cm-1 when the main axis is in nm), a
    # unit as for spectrum_axis (different from it), or none.
    spectrum_secondary_axis: Optional[str] = "auto"
    # Range of the spectra on the main axis, in its unit (cm-1, eV or nm), e.g. [200, 600];
    # omitted: from the lowest computed state to the last visible band, with a margin.
    spectrum_range: Optional[List[float]] = None

    @field_validator("spectrum_range")
    def validate_spectrum_range(cls, v):
        """Two different positive numbers (any order)."""
        if v is None:
            return v
        if len(v) != 2 or min(v) <= 0 or v[0] == v[1]:
            raise ValueError(f"Output spectrum_range must be two different positive numbers. Not {v} .")
        return sorted(v)

    # Views of the 3D pictures: auto (a second view only when one is not enough, see
    # utility_services.camera), 1 (never a second view) or 2 (always, except for linear
    # molecules).
    camera_views: Union[int, str] = "auto"
    # Colours of the iso-surfaces (MO, EDD, Fukui, NTO), see Colors; omitted: the defaults
    colors: Colors = Field(default_factory=Colors)
    # Iso-values of the iso-surfaces (fixed value and bounds of the enclosed share), see
    # Isovalues; omitted: the defaults (parameters.DEFAULT_ISOVALUES)
    isovalues: Isovalues = Field(default_factory=Isovalues)
    # Intensity of the specular reflections (white highlights) of the atoms, bonds and
    # iso-surfaces, 0-1; 0 = diffuse light only (the pictures before November 2026). Not on
    # the MEP surface. See scene_3d.SPECULAR.
    specular: float = Field(default=0.5, ge=0.0, le=1.0)
    # Renderer of the 3D pictures: vtk (Mayavi, default) or povray (ray-traced: anti-aliased
    # edges, soft shadows, ambient occlusion; about 4 s more per picture with 16 threads), see
    # visualization_engine/povray.py. povray_executable: path of POV-Ray when it is not in the
    # PATH nor in the conda environment. Without POV-Ray the pictures are rendered by VTK.
    renderer: str = "vtk"
    povray_executable: Optional[str] = None

    @field_validator("renderer")
    def validate_renderer(cls, v: str) -> str:
        """Accept vtk or povray."""
        v_lower = v.lower()
        if v_lower not in {"vtk", "povray"}:
            raise ValueError(f"Output renderer must be vtk or povray. Not '{v}' .")
        return v_lower

    @field_validator("camera_views", mode="before")
    def validate_camera_views(cls, v):
        """Accept auto, 1 or 2."""
        value = v.lower() if isinstance(v, str) else v
        if value in ("1", "2"):
            value = int(value)
        if isinstance(value, bool) or value not in ("auto", 1, 2):
            raise ValueError(f"Output camera_views must be auto, 1 or 2. Not '{v}' .")
        return value

    @field_validator("if_exists")
    def validate_if_exists(cls, v: str) -> str:
        """ask, new, overwrite or stop."""
        value = str(v).strip().lower()
        if value not in ("ask", "new", "overwrite", "stop"):
            raise ValueError(f"Output if_exists must be ask, new, overwrite or stop. Not '{v}' .")
        return value

    def report_folder(self) -> str:
        """Folder of the report, with the final separator: the one chosen at launch
        (execution_engine.output_folder, set_report_folder), else <output_path>/<name>."""
        folder = self._report_folder or os.path.join(self.output_path, self.molecule_designated_name)
        return folder if folder.endswith(os.sep) else folder + os.sep

    def set_report_folder(self, folder: str) -> None:
        """Folder chosen at launch (execution_engine.output_folder.resolve_output_folder)."""
        self._report_folder = folder

    @field_validator("spectrum_axis")
    def validate_spectrum_axis(cls, v: str) -> str:
        """wavenumber (cm-1), energy (eV) or wavelength (nm), returned as the unit name."""
        try:
            return unit_name(v)
        except ValueError:
            raise ValueError(f"Output spectrum_axis must be wavenumber (cm-1), energy (eV) or wavelength (nm). Not '{v}' .")

    @field_validator("spectrum_secondary_axis")
    def validate_spectrum_secondary_axis(cls, v) -> str:
        """auto, none, or a unit as for spectrum_axis (YAML null is none)."""
        if v is None or str(v).strip().lower() in ("none", "auto"):
            return "none" if v is None else str(v).strip().lower()
        try:
            return unit_name(v)
        except ValueError:
            raise ValueError(f"Output spectrum_secondary_axis must be auto, none, wavenumber (cm-1), energy (eV) "
                             f"or wavelength (nm). Not '{v}' .")

    @model_validator(mode="after")
    def check_spectrum_axes(self):
        """The top axis of the spectra must differ from the main one."""
        if self.spectrum_secondary_axis == self.spectrum_axis:
            raise ValueError(f"Output spectrum_secondary_axis must differ from spectrum_axis ({self.spectrum_axis}); "
                             "use none for no top axis.")
        return self

    @field_validator("dipole_convention")
    def validate_dipole_convention(cls, v: str) -> str:
        """Accept physics or chemistry."""
        v_lower = str(v).lower()
        if v_lower not in {"physics", "chemistry"}:
            raise ValueError(f"dipole_convention must be physics or chemistry. Not '{v}'.")
        return v_lower

    @field_validator("layout")
    def validate_layout(cls, v: str) -> str:
        """Accept full or minimal (any case)."""
        allowed = ("full", "minimal")
        v_lower = str(v).lower()
        if v_lower not in allowed:
            raise ValueError(f"must be full or minimal, not '{v}'.")
        return v_lower


class LoggingSettings(BaseModel):
    """``logging`` section: level of the messages (debug prints details and tracebacks).
    ``console`` (never read: the messages always go to the terminal) was removed on 06/12/2026
    (review step 12, Thomas Cauchy's decision); an older file that has it is accepted
    (yaml_loader.LEGACY_KEYS)."""
    level: str

    @field_validator("level")
    def level_must_be_valid(cls, v: str) -> str:
        """Accept debug, info, warning or error."""
        allowed = {"debug", "info", "warning", "error"}
        if v not in allowed:
            raise ValueError(f"Logging level must be one of: {allowed}. Not '{v}' .")
        return v

class Resources(BaseModel):
    """``resources`` section: number of threads of the run (``nproc``: grids, BLAS / OpenMP, POV-Ray); omitted,
    the cores allocated by Slurm, or outside Slurm those of the machine, at most 20
    (execution_engine.engine.resolve_nproc; 20 in every case until 15/12/2026). ``memory`` (a memory limit, planned) and ``mayavi_headless`` (the pictures are
    always drawn off screen), never read, were removed on 06/12/2026 (review step 12); an older
    file that has them is accepted (yaml_loader.LEGACY_KEYS).
    """
    nproc: Optional[int] = Field(default=None, ge=1)


class Config(BaseModel):
    """The whole YAML configuration: program of the log files (``program``), log files,
    quality control, output, logging and resources.
    """
    program: str
    logfiles: List[LogFile]
    quality_control: QualityControl
    output: Output
    logging: LoggingSettings
    resources: Resources = Field(default_factory=Resources)

    @field_validator("program", mode="before")
    def normalize_and_validate_program(cls, v: str) -> str:
        """Accept a program of SUPPORTED_PROGRAMS (lower case)."""
        if not v:
            raise ValueError("program must be specified")
        v_lower = v.lower()
        if v_lower not in SUPPORTED_PROGRAMS:
            raise ValueError(f"program '{v}' is not supported. Supported programs: {SUPPORTED_PROGRAMS}")
        return v_lower

    @field_validator("logfiles")
    def logfiles_must_not_be_empty(cls, v: List[LogFile]) -> List[LogFile]:
        """Require at least one log file."""
        if not v:
            raise ValueError("At least one logfile must be specified")
        return v

    # True when no entry was marked reference: true and choose_reference marked one
    _reference_automatic: bool = PrivateAttr(default=False)

    @property
    def reference_automatic(self) -> bool:
        """Whether the reference was chosen by quchemreport (no entry marked reference: true in the YAML file)."""
        return self._reference_automatic

    @model_validator(mode="after")
    def choose_reference(self) -> "Config":
        """With no entry marked ``reference: true``, mark the ground-state optimization: an entry of type opt or freq
        without an excited-state type, [opt, freq] first, then opt, then freq, then the first in the file.

        Why (decision D4 of Thomas Cauchy, 20/12/2026, docs/decisions/2026-12-20-reference-roles.md): the flag is
        optional; the logs of the energies are chosen per role (data_enrichment.reference_roles), and the reference
        still gives the geometry shown and the orbitals of the grids. The entry is marked here, before the logs are
        read, because the reading uses it (scanlog: atom order, logs that stop as the reference). The conformity
        checks stop when the ground-state logs of that charge and multiplicity do not have one nuclear repulsion energy
        and one medium (quality_check_engine.conformity.check_automatic_reference), so that the order of the file
        does not decide the reference among them; it still decides among equivalent logs (by_priority). A single
        point of an ion typed [opt, sp] or [sp, freq] stops at the reading since 20/12/2026 (scanlog.step_types);
        in a multi-step entry the reference model is the step typed opt or freq since 21/12/2026, not its first step
        with orbitals, which could be the single point of an ion (conformity.reference_model_index; Codex review of
        ce581b5, finding B1). An automatic choice is not a choice of the user: when two logs of a role disagree, the value is not
        given (reference_roles.choose), where a reference marked by the user would be used."""
        if any(entry.reference for entry in self.logfiles):
            return self
        ground, excited = {"opt", "freq"}, {"opt_es", "freq_es", "td_es", "sp_es"}
        eligible = [k for k, entry in enumerate(self.logfiles) if set(entry.type) & ground and not set(entry.type) & excited]
        if eligible:
            kind = lambda k: 0 if ground <= set(self.logfiles[k].type) else 1 if "opt" in self.logfiles[k].type else 2
            self.logfiles[min(eligible, key=lambda k: (kind(k), k))].reference = True
            self._reference_automatic = True
        return self
