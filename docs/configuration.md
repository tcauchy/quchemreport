# The YAML configuration file

A report is described by a YAML file: the log files to read, the checks to run and the parts
of the report. `example.yaml` at the root of the repository is a complete, commented example;
copy it and edit the values. This page lists every option.

General rules:

- indent with spaces, not tabs; write `true` / `false` without quotes;
- options marked *required* must be present, even when their part of the report is disabled;
- a wrong value stops QuChemReport before any log file is read, with a message naming the
  option (for instance `output.layout: must be full or minimal, not 'short'.`);
- an optional section left empty (`resources:` with its only line commented out) takes its default values;
- an unknown key stops QuChemReport too, with all the unknown keys and the closest known key of
  each, for instance `output.spectrum_axes (did you mean spectrum_axis?)`: a misspelt or misplaced
  option would otherwise keep its default value without anyone noticing. The keys of older files
  listed at the end of this page are accepted. (From 04/12/2026 an unknown key gave a warning,
  before that nothing.)
- an output whose data are missing in the log files is simply left out of the report.

## `program` (required)

Program of all the log files: `gaussian` or `orca` (GAMESS and NWChem are accepted but not
tested). All the log files must come from this program.

```yaml
program: gaussian
```

Until 07/12/2026 this key was `common_solver`; a file that has it is still read the same way.

## `logfiles` (required)

List of the log files, one entry per file:

| Key | Required | Meaning |
|---|---|---|
| `path` | yes | Path of the log file (`.log` for Gaussian, `.out` for ORCA). |
| `type` | yes | Type of calculation; for a file with several steps, one type per step in their order (e.g. `[opt, freq]`); for one job of several kinds, its types (ORCA `! Opt Freq`: `[opt, freq]`); see below. |
| `reference` | no, at most one entry | `true` for the reference calculation (see below); without it, quchemreport chooses one. |
| `excited_state_number` | for `opt_es`, `freq_es`, `td_es` (not `sp_es`) | Rank of the optimized excited state among **all** the excited states of its log, singlets and triplets together, in increasing energy (spin-orbit sublevels not counted); forbidden for the other types. It is 1 when the TD of the optimization computes one multiplicity only (Gaussian `td=(nstates=10,root=1)` for S1, `td=(triplets,...,root=1)` for T1; ORCA without `triplets true`), and 1 for T1 with ORCA `triplets true`, `iroot 1`, `irootmult triplet`, where T1 is the lowest state. When the TD computes both multiplicities, S1 comes after T1 (and often T2): its rank is 2 or more, read in the log at the final geometry (not tested yet: no such log among the test cases). A number that is not among the states of the log gives one warning, and the report has no emission part for that log. |

Types:

| Type | Calculation |
|---|---|
| `opt` | ground state optimization |
| `freq` | frequencies (ground state) |
| `sp` | single point, e.g. the cation and anion at the optimized geometry (Fukui functions) |
| `td` | vertical excited states (TD-DFT) |
| `opt_es`, `freq_es` | optimization / frequencies of an excited state (emission) |
| `td_es` | excited states computed at the optimized geometry of one of them: in a solvent, the vertical emission ([manual, section 5.8](manual/manual.md#58-optimized-excited-states-emission)) |
| `sp_es` | ground state at the optimized geometry of an excited state, in the solvent frozen by that state (Gaussian `NonEq=Read` or `NonEq=Load`): the vertical emission of the state-specific schemes, cLR and external iteration ([manual, section 5.8](manual/manual.md#58-optimized-excited-states-emission)). No `excited_state_number`; in one file after its TD step (Link1), the list `[td_es, sp_es]` with the number of the state |
| `nmr` | NMR (not shown in the report yet) |

The **reference** is the ground state optimization of the molecule, a log of type `opt` or `freq`
without an excited-state type (`opt_es`, `freq_es`, `td_es`, `sp_es`): the report stops otherwise,
because its energy is usually the zero of the adiabatic and 0-0 energies and the N-electron energy of the
ions (a `freq` log alone is accepted, but then gives no adiabatic nor 0-0 energy: that zero needs an
optimization). The molecule section, the orbitals, the MEP and the Fukui functions are drawn from it. It
should contain the basis set and the MO coefficients (see [the manual, section 2](manual/manual.md#2-preparing-the-calculations)), read
from its step of type `opt` or `freq` (the first that has them when there are two, never a single point of the
same file); if it does not, another log with them, with the same charge,
multiplicity, medium, geometry and orientation, and the same SCF energy within 1e-4 hartree (the same electronic
state: not the last SCF of an external iteration, in the field of an excited state), is used for the pictures (a
note names it); without
one, the report has no orbital, MEP or Fukui pictures.

`reference: true` is optional. Without it, quchemreport takes the entry of type `[opt, freq]`, else
`opt`, else `freq` (the first one in the file), says so in a note, and stops when the ground-state
logs with the charge and multiplicity of that entry (type `opt` or `freq`) do not have the same
nuclear repulsion energy or the same medium (the superposition and the mirror image are checked
by `checks.nuclear_repulsion` only). Some values come from the log that suits them rather than from
the reference: the zero-point energy of the ground state in a 0-0 energy (a frequency log with the
scale factor of the excited state) and the neutral molecule of the ions (in the medium and at the
geometry of each ion, a single point of the neutral molecule included). Logs that give the same
value within 1e-6 hartree are equivalent and taken in this order: the marked one, `[opt, freq]`,
`opt`, `freq`, a single point, then the order of the file. When they disagree, the value is not
given, unless one of them is marked `reference: true`, which is then used, with a note. The energy
zero of an optimized excited state follows the same rule among the converged ground-state optimizations in
its medium and at its level of theory (a frequency job is not one, nor the frequency step of an ORCA file; an optimization that did not
converge is left out; an imaginary frequency at that geometry refuses the adiabatic and 0-0 energies). With
several media, each excited state gets the optimization of its medium: this needs `checks.solvent: false`
and, when the optimized geometries of the media differ (the usual case), `checks.nuclear_repulsion: false`
and `reference: true` on one of them (the automatic choice stops with two media).
The JSON export names the log of the ground-state energy and zero-point energy of each optimized
state and the neutral molecule of each ion (not yet the ground state of a state-specific absorption
computed alone); the PDF adds one sentence under the table of the log files when one of them is not
the reference ([decision record](decisions/2026-12-20-reference-roles.md)).

```yaml
logfiles:
  - path: "calc/OPT.log"
    type: opt
    reference: true
  - path: "calc/FREQ.log"
    type: freq
  - path: "calc/TD.log"
    type: td
  - path: "calc/OPT_ES1.log"
    type: opt_es
    excited_state_number: 1
```

A log file with several jobs (Gaussian `--Link1--`, including the frequency step that Gaussian adds to an
`opt freq` job; ORCA `$new_job`) is split into steps, and step k gets the k-th type of the list: `[opt, freq]` for
a Gaussian `opt freq` job, `[opt, sp]` for an optimization followed by a single point of an ion. A file of one
step gets every type of its list, checked together (ORCA `! Opt Freq`: `[opt, freq]`); a Gaussian `opt freq` job
whose frequency step was interrupted has one completed step, so `[opt, freq]` stops: give `opt`. Each type is
checked against what the step is, read through cclib (its route or keywords for an optimization, its frequencies,
its excited states): a type that the step does not have stops the report (a single point declared `opt`, a
frequency job declared `opt`), and so does `sp` or `sp_es` on an optimization or a frequency job; a single point may
have excited states (the TD step of a cLR file, `[td_es, sp_es]`); `nmr` is not checked. The order of the list is
kept whenever it fits the steps, even if another order would fit too. When it does not and exactly one other order
fits, that order is used, with a warning; when several other orders fit, or none, or when the numbers of steps
and types differ, the report stops and gives what each step is (decision of Thomas Cauchy, 20/12/2026; until then
every step got the whole list).

## `quality_control` (required)

Checks that the log files describe one molecule at one level of theory. A failed check stops
the program with the values that differ.

| Key | Values | Meaning |
|---|---|---|
| `checks.formula` | `true`/`false` | Same molecule (formula without charge). |
| `checks.theory` | `true`/`false` | Same functional, with its dispersion correction, and same basis set. |
| `checks.nuclear_repulsion` | `true`/`false` | Same conformer for the ground state calculations (optimized excited states are left out): same nuclear repulsion energy, then, after superposition by rotation, atoms less than 0.01 Å apart (root mean square). A mirror image (the other enantiomer, which has the same nuclear repulsion energy) stops too. Also: a `td_es` or `sp_es` log must be at the geometry of an `opt_es` or `freq_es` log (same test), and no log of these four types may be at the geometry of the ground state (a TD there is the absorption, type `td`). |
| `checks.charge` | `true`/`false` | Same charge, single points apart. |
| `checks.multiplicity` | `true`/`false` | Same multiplicity, single points apart. |
| `checks.ground_state_optimization` | `true`/`false` | At least one `opt` or `freq` calculation. |
| `checks.solvent` | `true`/`false` | Same medium: same implicit solvent, solvation model and dielectric constant, or all in the gas phase. `false` accepts a mixture (for instance a gas-phase optimization with a TD-DFT in a solvent): the program goes on with a warning listing the medium of each log, except without `reference: true`: the automatic choice still stops when two ground-state optimizations (or frequency logs) are in two media (mark one). |
| `checks.program_version` | `true`/`false` | Same version of the program, as the report writes it (ORCA 6.1.0, Gaussian 09 revision D.01): ORCA 7.0.0 and 7.0.1 differ. `false` (default) goes on with a warning listing the version of each log; `true` stops. A program can change its defaults between versions: the ORCA 7.0 and 6.1 reports of acetone agree within numerical noise except the spin-orbit couplings (phosphorescence lifetime 0.4 % different; measured on 12/12/2026). |

All checks default to `true`, except `checks.program_version` (`false`).

Why `checks.solvent` stops by default: the conceptual DFT indices and Fukui functions combine
the reference with its cation and anion. Measured on formaldehyde (PBE0, a gas-phase reference
with ions in water, `tests/data/gaussian/h2co` and `orca6/h2co`): I moves by the solvation
energy of the neutral molecule (−0.05 eV with SMD, −0.15 eV with CPCM) and A by its opposite, the
condensed f+ of
the oxygen by up to 0.09 e, and the Fukui grids by 0.13 to 0.18 e, more than the solvent
itself changes them (0.06 to 0.10 e). See `docs/decisions/2026-12-04-solvent-consistency.md`.
The medium is the one cclib reads in the log (checked with Gaussian 09 and ORCA 6.1). When the
input of a log asks for a solvent whose model cclib does not read (Gaussian Onsager model
`scrf=dipole`, ORCA openCOSMO-RS `COSMORS`), its medium is **unknown**: a warning names the log,
the report shows "unknown (the input asks for ..., model not read)", and unknown media are
compared through their input keyword (the same keyword in every log passes; unknown with gas
phase is a mixture). A log without solvation keyword is in the gas phase.

## `output` (required)

| Key | Default | Meaning |
|---|---|---|
| `output_path` | required | Folder of the reports; the report is written in `<output_path>/<molecule_designated_name>/`. |
| `molecule_designated_name` | required | Name of the molecule (title of the report, name of the folder and of the file). |
| `layout` | `full` | The form of the report: `full` (title page, headers, full hashes in the provenance) or `minimal` (plain title, easy to convert to a word processor for supporting information). The content is the same, decided by `output.include`. Named `verbosity` (`full`, `si`, `text`) until 10/12/2026: `verbosity: full` is still read as `layout: full`, `verbosity: si` as `layout: minimal` (with a warning: `si` also left out the MEP, population analysis, CDFT indices, Fukui pictures, Jablonski diagram, mass and InChI), and `verbosity: text` stops (set the picture options of `output.include` to false for a report without pictures). The PDF is `<name>_<layout>_report.pdf`. |
| `image_size` | 1200 | Side of the square 3D pictures, in pixels (200 to 8000). 1200 px is 360 dpi in an 8.5 cm column; 2000 px is 600 dpi. |
| `image_grid_reduction` | 2 | The orbital (MO), MEP and NTO pictures are drawn on every k-th point of the computation grid (0.075 bohr): 1 = full grid, 2 = 0.15 bohr, 3 = 0.225 bohr. The numerical results always use the full grid. Measured gains and advice: [Grid reduction of the pictures](#grid-reduction-of-the-pictures) below; for a publication, 1. |
| `image_grid_reduction_sensitive` | 1 | Same, for the density pictures, whose small lobes show facets from k = 2: EDD, transition density, Fukui functions and dual descriptor. |
| `if_exists` | `ask` | When `<output_path>/<molecule_designated_name>` already holds a report: `ask` (in a terminal, choose a new folder, to overwrite or to stop; without a terminal, e.g. a Slurm job, quchemreport stops at once with a message), `new` (a new folder `<name>_2`, `<name>_3`...), `overwrite` (the files made by quchemreport are deleted first; the other files of the folder are kept) or `stop`. |
| `export_json` | `true` | Writes `<molecule_designated_name>_results.json` beside the PDF: every number of the report (molecule, each log with its energies, frequencies and excited states, reactivity indices, MEP extrema, NTO weights, phosphorescence), the warnings of the run and its provenance. Units are in the names of the keys (`energy_eV`, `wavelength_nm`...); atoms and states are numbered from 1; `null` for a value that does not exist. Format `"schema_version": "0.1 (draft)"`: it may still change until it is declared stable. |
| `dipole_convention` | `physics` | Direction of the dipole arrow of `include.molecule.ground_state_dipole`: `physics`, from the negative to the positive end (the vector printed by the programs), or `chemistry`, from the positive to the negative end. The caption says which. |
| `spectrum_axis` | `wavenumber` | Main axis of the UV-visible, CD, emission, CPL and phosphorescence spectra: `wavenumber` (or `cm-1`) and `energy` (or `eV`), linear in energy and decreasing to the right, or `wavelength` (or `nm`, as most experimental spectra). |
| `spectrum_fwhm` | 3000 | Full width at half maximum of the Gaussian bands of the spectra, in cm⁻¹ (absorption, CD, emission, CPL, phosphorescence); the selection of the excited states (`relevant`) finds its bands with the same width, so that the bands selected are those of the spectra. |
| `spectrum_secondary_axis` | `auto` | Unit of the top axis of the spectra: `auto` (nm, or cm⁻¹ when the main axis is in nm), `wavenumber`/`cm-1`, `energy`/`eV`, `wavelength`/`nm` (different from the main axis), or `none` (no top axis). |
| `spectrum_range` | automatic | Range of the spectra on the main axis, in its unit (cm⁻¹, eV or nm), for example `[200, 600]` in nm. Automatic: from the lowest computed state, even a dark one (shown as an open circle), to the last band that can be seen (curve or stick above 0.5 % of the largest), with a margin of 10 % of that range on each side. A dark state above the visible bands is left out: the states above the last computed one, which could cover it, are unknown. |
| `camera_views` | `auto` | Views of the 3D pictures: `auto` (a second picture, at 60-90 degrees, only when one view is not enough, see [the manual, section 5.2](manual/manual.md#52-orbitals-and-how-the-3d-pictures-are-drawn)), `1` (never a second picture) or `2` (always, for example to show a stereocentre from two sides; linear molecules keep one view, their side views being all the same). |
| `colors` | see below | Colours of the iso-surfaces of the 3D pictures, below. |
| `isovalues` | see below | Iso-values of the iso-surfaces of the 3D pictures, below. |
| `renderer` | `vtk` | Renderer of the 3D pictures: `vtk`, or `povray` for ray-traced pictures (anti-aliased edges, soft shadows, ambient occlusion), about 4 s more per 1200 px picture with 16 threads. The scene and camera are those of VTK, so the framing and the labels are the same. Without POV-Ray, a warning is printed and VTK renders the pictures. |
| `povray_executable` | none | Path of the POV-Ray executable, when it is neither in the `PATH` nor in the conda environment of quchemreport. |
| `specular` | 0.5 | Specular reflections (white highlights, glossy look) of the atoms, bonds and iso-surfaces, 0 to 1; 0 is diffuse light only, as before November 2026. The MEP surface keeps diffuse light, so that no highlight hides its colour scale. |
| `include` | required | Parts of the report, below. |

### Grid reduction of the pictures

`image_grid_reduction` (MO, MEP, NTO, default 2) and `image_grid_reduction_sensitive` (EDD,
transition density, Fukui functions, dual descriptor, default 1) set the grid of the 3D pictures:
every k-th point of the 0.075 bohr grid of the computations. The numbers of the report never
depend on k; the iso-values, computed on the points drawn, move by less than 2 %.

Every picture of four reports (H2CO, camphor, azulene, [6]helicene; 1200 px) was drawn at
k = 1, 2 and 3 and compared (December 2026):

| Pictures | Faster to draw at k = 2 than at k = 1 | k = 2 | k = 3 |
|---|---|---|---|
| MEP | 1.2 to 2.2 times | no visible change | no visible change |
| MO | 2.0 to 2.8 times | same picture; in a zoom, small lobes slightly angular | small lobes polyhedral |
| NTO | 2.3 to 4.6 times (azulene: 369 s -> 95 s) | same as MO | small lobes polyhedral, some shapes change |
| EDD, transition density, Fukui | 1.4 to 2.3 times | facets on the small lobes | clearly faceted, spiky small lobes |

The NTO gain is the largest because their orbitals are computed on the reduced grid; the other
pictures only draw values already computed. The gain grows with the size of the molecule. k = 3 is
faster still (azulene, all pictures: 487 s at k = 1, 152 s at k = 2, 111 s at k = 3) but shows
facets on every kind of picture except the MEP.

For the figures of a publication we advise k = 1 for every picture:

```yaml
output:
  image_grid_reduction: 1
  image_grid_reduction_sensitive: 1
```

Study, boards and decision (Thomas Cauchy, 10/12/2026):
[decisions/2026-12-10-grid-reduction.md](decisions/2026-12-10-grid-reduction.md).

### `output.colors`

Colours of the positive and negative parts of the iso-surfaces. Every key is optional; an
omitted colour keeps its default:

| Key | Positive (default) | Negative (default) |
|---|---|---|
| `MO` | `"#66003C"` purple (Tyrian purple): one orbital phase | `"#FFEBDC"` cream: the other phase |
| `EDD` | `"#008080"` blue: density gained (excited electron); also the charge-transfer dipole arrow | `"#FFEBDC"` cream: density lost (hole) |
| `fukui` | `"#008080"` blue: F+ (electrophilic), F- (nucleophilic), dual descriptor (electrophilic) | `"#FFEBDC"` cream: dual descriptor (nucleophilic) |
| `NTO` | `"#5B6A8F"` blue-grey: one phase of the hole and electron orbitals | `"#FFEBDC"` cream: the other phase |
| `transition_density` | `"#F28000"` orange: positive charge transition density | `"#FFEBDC"` cream: negative charge transition density (the transition dipole goes from cream to orange) |

```yaml
output:
  colors:
    NTO: {positive: "#2F4B7C", negative: lightpink}
    EDD: {positive: [0.0, 0.4, 0.7], positive_name: "dark blue"}
```

A colour is `"#RRGGBB"` (quoted: `#` starts a YAML comment), a colour name known to matplotlib
(`teal`, `lightpink`, `tab:blue`...) or `[r, g, b]` with values in 0-1. The captions of the
report name the colours: `positive_name` / `negative_name` when given, otherwise the colour word,
otherwise a plain name made from the value ("greyish blue", "light pink"). Unknown keys stop the
program (a misspelt `postive` would otherwise leave the default silently).

The NTO colours were green and gold until November 2026; they were replaced because they merge
for red-green colour-blind readers (CIEDE2000 difference 18 for protanopia, 45 in normal vision),
while the blue-grey (from the oleron map of F. Crameri) and the cream differ mainly in lightness
and stay at 44-47 for protanopia, deuteranopia and tritanopia. Choose pairs of a dark and a
light colour for the same reason; they also survive grey-scale printing. The light surfaces are
cream rather than white, so that a small lobe is not taken for a hydrogen (white spheres); a
paler cream such as `#FFF3F0` already looks white once shaded. The MEP colour scale (turbo) is
not set here.

### `output.isovalues`

Iso-values of the iso-surfaces. Each picture is drawn at one value +/-c for both signs: the
fixed `value`, unless the surfaces would then enclose less than `min_share` or more than
`max_share` % of psi^2 (orbitals) or of |f| (densities); then the value enclosing that bound.
The bound protects from nearly empty pictures (diffuse orbitals, weak densities) and from
surfaces merging into one blob (small molecules); a bound whose value differs from the fixed
one by less than 5 % is not applied. Every key is optional; an omitted one keeps its default:

| Key | `value` (atomic units) | `min_share` | `max_share` |
|---|---|---|---|
| `MO` | 0.05 bohr^-3/2 | 30 | 80 |
| `NTO` | 0.05 bohr^-3/2 | 30 | 80 |
| `EDD` | 0.0025 e/bohr^3 | 15 | 50 |
| `transition_density` | 0.0025 e/bohr^3 | 15 | 50 |
| `fukui` (also the dual descriptor) | 0.0025 e/bohr^3 | 15 | 50 |

```yaml
output:
  isovalues:
    MO: {value: 0.03}                         # bounds 30-80 % kept
    EDD: {min_share: 0, max_share: 100}       # always 0.0025, e.g. to compare a series
```

`min_share` and `max_share` are percentages, 0 to 100, with `min_share` not above `max_share`
(after the defaults fill the omitted one). Unknown keys stop the program. Why these defaults
(study of 442 pictures, picture boards, Thomas Cauchy's decision of 08/12/2026):
[decisions/2026-12-08-isovalues.md](decisions/2026-12-08-isovalues.md). Until 08/12/2026 each
sign was drawn at the value holding 20 % (orbitals) or 30 % (others) of the sum of its values.

### `output.include`

Every key below is required (write `false` to disable a part).

**`molecule`**

| Key | Meaning |
|---|---|
| `molecule_representation` | Picture of the molecule with the atom numbers (and of the other topologies, if any). |
| `atomic_coordinates` | Tables of the atomic coordinates, in the last section of the report (the reference first). |
| `ground_state_dipole` | Optional, `false` by default. Picture of the ground-state dipole moment of the reference beside its topology picture: one arrow, 1 D = 1 bohr, centred on the origin used by the program (Gaussian: the centre of nuclear charges in its standard orientation; ORCA: the centre of mass), drawn as `output.dipole_convention` says. For an ion the caption says that the arrow depends on this origin. |

**`computational_details`**: table of the program, method, functional (with its dispersion
correction), basis set, DFT integration grid, RI approximation, auxiliary basis sets, solvent and
convergence criteria of each log file. The grid, the RI and the auxiliary basis sets are shown, not
compared.

**`wavefunction`**

| Key | Meaning |
|---|---|
| `MO_analysis.MO_list` | Orbitals to analyse: `homo`, `lumo`, with an offset (`homo-1`, `lumo+2`). Required when `energies` or `MO_diagrams` is true. |
| `MO_analysis.energies` | Energies of these orbitals. |
| `MO_analysis.MO_diagrams` | Pictures of these orbitals. |
| `MEP_maps` | Molecular electrostatic potential on the molecular surface, with its minima and maxima (see [the manual, section 5.3](manual/manual.md#53-molecular-electrostatic-potential)). Memory-hungry for large molecules: if it fails, the report goes on without it. |
| `population_analysis` | Atomic charges that deviate from the mean (Mulliken, Hirshfeld, CM5 when available). |

**`frequencies`**: `thermo_data` (thermochemistry) and `IR_spectrum` (intense IR vibrations); optional
`thermochemistry_scale_factor` and `IR_scale_factor` (default `null`, between 0.5 and 1.5): frequency scale
factors of your choice, separate because the literature gives separate factors for the zero-point energy and
the fundamentals of a method and basis set (e.g. the NIST CCCBDB). The report adds a column of scaled values
beside those of the program and says that the factor was given by the user: QuChemReport does not check its
value or its source. Thermochemistry: only the vibrational part of the values of the program is recomputed
(zero-point energy, thermal energy, enthalpy, entropy and free energy), the energies as harmonic oscillators
and the entropy with the model of the program (harmonic for Gaussian, quasi-RRHO for ORCA): at 0.97 this
gives the values of Gaussian 09 and ORCA 7.0 scaled by themselves within 1e-6 hartree. A log whose
frequencies the program already scaled (Gaussian `Freq=ReadIsotopes`, ORCA `ScalFreq`), or whose factor it
does not print, keeps the values of the program: the factor is not applied on top, and the report says so.

**`reactivity`**: `CDFT_indices` (what needs no grid: conceptual DFT global indices and
condensed Fukui functions, from the energies and atomic charges) and `fukui_functions` (3D
Fukui functions and dual descriptor, computed on a grid). `fukui_functions: true` sets
`CDFT_indices` to true, with a Note: the indices use the same single points and cost nothing
more. They need the single point of the cation (I, f−) or of the anion (A, f+) at the reference
geometry (type `sp`); the global indices other than I and A need both. With ions in another medium
(`checks.solvent: false`), a log of the neutral molecule in their medium is used when given (see the
manual, section 5.5).

**`excited_states`** (logs of type `td`)

| Key | Meaning |
|---|---|
| `selection.mode` | States shown in the tables and pictures (density differences, NTO, transition densities and dipoles): `relevant` (default, below), `dominant_only` (former rule: the first five, then f > 0.1 or abs(R) > 10), `first_n` or `all_states`. |
| `selection.band_share` | `relevant`: smallest band kept, as a share of the largest band of the same spectrum (default 0.20). |
| `selection.max_selected_states` | `relevant`: largest number of states shown (default 15); not the number of states computed. |
| `selection.states` | `relevant`: states always shown, by name or number in the log, e.g. `[S4, T2]`. |
| `selection.first_n` | Number of states for `first_n`. |
| `transitions` | Table of the states (wavelength, strengths, main excitations, charge-transfer indices). |
| `absorption_spectrum`, `CD_spectrum` | Spectra (Gaussian broadening). The CD spectrum (and the CPL spectrum of an optimized excited state) is only drawn when the geometry of the log is chiral (not superimposable on its mirror image: more than 1.5 pm apart once superimposed) and a rotatory strength is above 0.001 × 10⁻⁴⁰ cgs; otherwise the report says why it is missing (achiral geometry, whose rotatory strengths are numerical noise, or a flat spectrum). |
| `electron_density_difference` | 3D pictures of the density difference, transition density and transition dipole of each selected state (only drawn when true, since 10/12/2026; the grids are also computed for `transitions`: Lambda, d_CT, q_CT). |
| `natural_transition_orbitals.enabled` | Natural transition orbitals of the selected states (default `false`). |
| `natural_transition_orbitals.max_pairs` | Pairs shown per state (default 2). |
| `natural_transition_orbitals.min_weight` | Minimum relative weight of a pair (default 0.01). |

**`optimized_excited_states`** (logs of type `opt_es`): `transitions`, `emission_spectrum`,
`CPL_spectrum`, `electron_density_difference` of the emitting state. `transitions` gives two tables: the
emitting states, and their adiabatic, 0-0 and vertical energies with the Stokes shift and the fluorescence rate
([manual, section 5.8](manual/manual.md#58-optimized-excited-states-emission)). For the 0-0 energy, add the
frequencies of the ground state (`freq`) and of the excited state (`freq_es`).

**`NMR`**: accepted but not shown in the report yet.

## `logging` (required)

| Key | Values | Meaning |
|---|---|---|
| `level` | `debug`, `info`, `warning`, `error` | Messages shown in the terminal. `info`: the progress (standard output), the notes, warnings and errors (standard error). `warning`: only the warnings and errors; `error`: only the errors. `debug`: also the details of the tests, the tracebacks and the pdflatex output, and the `.aux` and `.log` files of LaTeX are kept (the `.tex` file is always kept). Until 06/12/2026 `warning` and `error` acted as `info`. Whatever the level, every message is written in `quchemreport.log`, in the folder of the report. |

## `resources` (optional)

| Key | Default | Meaning |
|---|---|---|
| `nproc` | cores allocated | Threads of the run: grid computations (orbitals, MEP, densities), linear algebra and POV-Ray. Omitted: the CPUs reserved per task (`--cpus-per-task`, `SLURM_CPUS_PER_TASK`; else the cores Slurm bound to the job), or outside Slurm the cores of the machine, at most 20 (20 in every case until 15/12/2026). Above the allocated cores, a warning: the threads share the cores and the run is slower. quchemreport.log gives the number used and where it comes from. |

## Ignored keys of older files

These keys, still present in older YAML files, are accepted and ignored. They give no warning,
only a Note with `logging.level: debug`.

- `camera_view`: the points of view of the pictures are chosen automatically from the geometry
  (see [the manual, section 5.2](manual/manual.md#52-orbitals-and-how-the-3d-pictures-are-drawn)); only their number can be set, with `output.camera_views`.
- `output.include.NMR`: not shown in the report yet.
- Removed on 06/12/2026 because they were never read (the planned ones are in the
  [development plan](roadmap.md)): `quality_control.method_consistency` (a strict or lax
  comparison of the methods is planned), `output.format` (the report is a PDF; other formats are
  planned), `resources.memory` (a memory limit is planned), `resources.mayavi_headless` (the
  pictures are always drawn off screen), `logging.console` (the messages always go to the
  terminal), `output.include.molecule.molecule_identification` (the identification table of the
  molecule is always shown).

## Renamed keys

These keys of older YAML files are read under their new name, with a Note with
`logging.level: debug` only; a file that has both names stops.

- `common_solver` (until 07/12/2026) is now `program`.
