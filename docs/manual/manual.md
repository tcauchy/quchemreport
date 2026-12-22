# QuChemReport manual

QuChemReport turns the log files of quantum chemistry calculations on one molecule (Gaussian,
ORCA) into a PDF report: checked, computed on a grid where needed, illustrated, with every number
also exported. This manual is for chemists who know DFT and TD-DFT: it says what QuChemReport
computes, how, with which conventions and thresholds, and where its limits are. Every key of the
YAML file is described in [The YAML configuration file](../configuration.md), every message in
[Troubleshooting](../troubleshooting.md); the values known to be wrong are in
[Known errors](../known_errors.md).

The figures come from the reports of acetone (Gaussian 09, PBE0/6-31G(d); ORCA 7.0,
PBE0/def2-SVP) and of camphor (Gaussian 09), whose logs are in `tests/data` and whose inputs and
YAML files are in [`examples/`](../../examples).

## 1. What QuChemReport does

![Four of the 14 pages of the report of acetone (Gaussian 09, 8 log files, every part on): molecule and log files, MEP, Fukui functions and excited states, transition densities and dipoles.](figures/fig01_overview.png)

1. **Reading.** The logs are read by [cclib](https://cclib.github.io) (a multi-step file, Gaussian
   `--Link1--` or ORCA compound job, is split into its steps first).
2. **Checks.** The logs must describe one molecule, one conformer, at one level of theory, with one
   program: QuChemReport compares them and stops, or warns, when they do not (section 6).
3. **Computations.** Everything that is not printed by the program is computed by QuChemReport
   from the basis set and the molecular orbital coefficients of the logs, on a grid of 0.075 bohr
   ([QMCkl](https://github.com/TREX-CoE/qmckl)): orbitals, electron density and electrostatic
   potential, Fukui functions, density differences, transition densities, natural transition
   orbitals, charge-transfer indices.
4. **Output.** A PDF report (LaTeX), its pictures as PNG files for slides and papers, the spectra
   as text, every number in a JSON file, and `quchemreport.log` with every message and the
   provenance of the run.

**Programs.** Tested on real calculations with Gaussian 09 D.01, ORCA 6.1 and ORCA 7.0. Gaussian
16 and ORCA 5 are read by the same cclib code (Gaussian 16 only checked through cclib's own tests,
ORCA 5 with one test log). The other programs read by cclib (GAMESS, NWChem, Q-Chem, Psi4...) are
accepted but not tested: a warning and the report say so.

## 2. Preparing the calculations

QuChemReport can only show what the program printed, and every picture is rebuilt from the basis
set and the MO coefficients: **these must be printed** in the reference calculation, and in every
calculation whose densities are drawn. When the reference has none, the pictures of the molecule use another
ground-state calculation that has them (same charge, multiplicity, medium, geometry and orientation, and the same
SCF energy within 10$^{-4}$ hartree, a TD log included), named in a note; with none, the report has no orbital, MEP or Fukui pictures. All the calculations must use the same functional, with the
same dispersion correction, the same basis set and the same solvent model (or all in the gas
phase), with one program; QuChemReport stops otherwise.

| To get | Calculation (YAML `type`) | Gaussian | ORCA |
|---|---|---|---|
| everything: molecule, orbitals, MEP, charges | ground-state optimization, the **reference** (`opt`) | `pop=full gfprint` | `%output Print[ P_Basis ] 2 Print[ P_MOs ] 1 end` |
| thermochemistry, IR, check of the minimum | frequencies (`freq`, or `[opt, freq]` in one file) | `freq geom=check guess=read` | `! Opt Freq` |
| conceptual DFT indices, condensed Fukui functions | cation and anion at the optimized geometry (`sp`, one entry each) | `geom=check`, charge and multiplicity `1 2` / `-1 2` | `* xyzfile 1 2 OPT_FREQ.xyz` / `-1 2` |
| 3D Fukui functions, dual descriptor | the same, with their orbitals | `pop=full gfprint` | `Print[ P_MOs ]` |
| absorption spectrum, transitions | vertical excited states (`td`) | `td=(nstates=10)`; triplets: `td=(triplets,nstates=10)` | `%tddft nroots 10 end`; triplets: `triplets true` |
| density differences, transition densities, NTO, $\Lambda$, $d_{CT}$, $q_{CT}$ | the same, with its own orbitals, at the geometry of the reference | `pop=full gfprint geom=check` | `Print[ P_Basis ] 2 Print[ P_MOs ] 1`, `* xyzfile 0 1 OPT_FREQ.xyz` |
| exact density differences, NTO and transition densities | the same, with every amplitude printed | `IOp(9/40=4)` | `tprint 1e-8` |
| CD spectrum, $g$ | the same, chiral molecule | (printed by default) | (printed by default) |
| emission and CPL spectra, emission density difference | optimized excited state (`opt_es` + `excited_state_number`) | `td=(nstates=10,root=1) opt` | `iroot 1` (`irootmult triplet` for T1) with `Opt` |
| spin-orbit couplings, Jablonski diagram, phosphorescence | TD and T1 optimization with SOC (`td`, `opt_es`) | not available | `dosoc true` |
| Hirshfeld and CM5 charges | any | `pop=hirshfeld` (both) | `! Hirshfeld` (no CM5) |

**Finished calculations.** Every log must end normally (Gaussian `Normal termination`, ORCA
`ORCA TERMINATED NORMALLY`); the last step of a file without it is ignored, with a warning.
ORCA in parallel (`%pal`) calls the `mpirun` of the system: when a conda environment of yours
provides MPICH, ORCA stops in `MPI_Init`; put `export PATH=/usr/bin:$PATH` in the job script before
calling ORCA.

**One type per step.** A file with several steps (Gaussian `--Link1--`, and the frequency step that
Gaussian adds to an `opt freq` job) is one YAML entry with one type per step, in their order: `[opt, freq]`,
`[opt, sp]` for an optimization then an ion. An ORCA `! Opt Freq` job is one step, typed `[opt, freq]`. Each type
is checked against what the step contains (optimization, frequencies, excited states, read by cclib): a single
point declared `opt` stops the report; types in another order are put in the only order that fits, with a warning,
and the report stops when several orders or none fit. A Gaussian `opt freq` job whose frequency step was
interrupted has one completed step: type it `opt`.

**Same geometry, same orientation.** Start every calculation at the optimized geometry from the
optimization itself: Gaussian `geom=check guess=read` from a copy of its checkpoint, ORCA
`* xyzfile 0 1 OPT_FREQ.xyz`. The grids of every calculation are drawn with the atoms of the
reference: a calculation in another orientation loses its pictures, with a warning (the 3D Fukui functions of
the single points; the density differences, transition densities, NTO, $\Lambda$, $d_{CT}$ and $q_{CT}$ of a TD,
which also needs its own orbitals, see "Not needed" below). The emission density difference of an optimized excited
state is drawn at its own geometry when its log prints its orbitals; otherwise with the orbitals and atoms of the
reference, approximate (section 5.8).

**Excitation amplitudes.** The density differences, transition densities and NTO are built from
the excitation amplitudes printed in the log. By default the programs print only the large ones
(Gaussian $|c| > 0.1$, ORCA weight $c^2 > 0.01$); the pictures can then be off by tens of % even
when the printed amplitudes of a state sum to more than 0.99. The report gives the printing cutoff
of each log, and says "approximate" for the states whose printed amplitudes sum to less than 0.99,
for the density differences, $\Lambda$, $d_{CT}$ and NTO when the cutoff is above $|c| = 10^{-3}$
(`IOp(9/40=3)`, `tprint 1e-6`) and for the transition densities when it is above $|c| = 10^{-4}$ (`IOp(9/40=4)`,
`tprint 1e-8`). For quantitative pictures, print every amplitude (`IOp(9/40=4)`, `tprint 1e-8`); the log is larger
and the report longer, in the computation of the excited-state grids: +10 % for acetone, +70 % for camphor
(5 to 8 min).

**ORCA: keep the Tamm-Dancoff approximation** (the default). With `tda false`, ORCA prints for each
excitation the weight $X^2 - Y^2$ only, not its signed amplitude: the report then has the energies,
strengths and spectra, but no density differences, NTO, $\Lambda$, $d_{CT}$, $q_{CT}$ or main
excitations for these states.
Exception, the CD and CPL of a chiral molecule: in TDA the length and velocity rotatory strengths do
not converge to each other with the basis set (in full TD-DFT they do), and the report draws both
curves where they disagree. To remove the ambiguity, add a second calculation with `tda false` at the
same geometry, given as another `td` log of the same YAML file: the report then has the TDA log for
the densities and the full TD-DFT log for the CD (velocity gauge).

**`excited_state_number`** counts all the excited states of the `opt_es` log, singlets and triplets
together, in increasing energy: 1 for S1 of a singlet-only job and for T1; for S1 of a job that
also computes the triplets, its rank among all of them (2 or more).

**Scaled frequencies.** When the program scales the frequencies (Gaussian `Freq=ReadIsotopes`, ORCA
`%freq ScalFreq`), the report reads the factor and gives it under the thermochemistry, the 0-0 energy and
the IR table: Gaussian scales the thermochemistry only and prints the frequencies unscaled, ORCA scales
both. With Gaussian, put `Freq=ReadIsotopes` in a job of its own, or in a `--Link1--` step that reads the
checkpoint: in one `Opt Freq=ReadIsotopes` job, Gaussian 09 reads the factor for the optimization and
drops it in the frequency step it adds, without any message (Gaussian 16 not checked).

**Not needed.** The reference need not be a separate file (an `[opt, freq]` file: its first step
with MO coefficients; in an `[opt, sp]` file, the optimization, whose orbitals may come from the neutral single point
as in the note above). Frequencies, single points and TD need no orbitals for their numbers; the Fukui pictures
need those of the single points. The table and spectra of a TD need no orbitals; its density differences,
transition densities, NTO, $\Lambda$, $d_{CT}$ and $q_{CT}$ need its own (Gaussian `pop=full gfprint`, ORCA
`Print[ P_Basis ] 2` and `Print[ P_MOs ] 1` in the TD itself): the amplitudes refer to the orbitals of the TD
calculation, whose signs and order those of another log need not share (ORCA redoes the SCF of a TD and changes the
sign of about half of the orbitals of acetone; Gaussian, even with `guess=read`, may swap two degenerate orbitals, as
the $\pi_g$ of O$_2$). Without them, the report gives none of these, and says what to add. Effective core potentials
(LANL2DZ, def2 on heavy atoms, `GenECP`) and implicit solvents (PCM, SMD, CPCM) are read.

Complete inputs for acetone, every type of calculation, are in
[`examples/acetone`](../../examples/acetone) (`jobs.txt` gives the order and the checkpoint or
geometry each job starts from).

## 3. The YAML file

A report is described by a YAML file. Start from the commented example and change what you need;
**every section of the example must stay in the file**, even switched off, and an unknown or
misspelt key stops the program at once with the closest correct one.

```bash
cp /applis/quchemreport/example.yaml report.yaml
```

The parts that change from one report to the next (acetone with Gaussian, every part on;
[`examples/acetone/gaussian/report.yaml`](../../examples/acetone/gaussian/report.yaml)):

```yaml
program: gaussian

logfiles:
  - path: "OPT.log"        # relative to the folder where the command is run
    type: opt
    reference: true        # optional, at most one: the ground-state optimization (opt or freq)
  - path: "FREQ.log"
    type: freq
  - path: "TD.log"
    type: td
  - path: "TD_T.log"
    type: td
  - path: "SPplus.log"     # cation at the optimized geometry
    type: sp
  - path: "SPminus.log"    # anion
    type: sp
  - path: "OPT_ES1.log"
    type: opt_es
    excited_state_number: 1

output:
  output_path: "./output"
  molecule_designated_name: "acetone"   # name of the folder and of the PDF
  if_exists: overwrite                  # ask (stops a batch job), new, overwrite or stop
  include:
    reactivity:
      CDFT_indices: true
      fukui_functions: true
    excited_states:
      natural_transition_orbitals:
        enabled: true
    optimized_excited_states:
      transitions: true
      emission_spectrum: true
      CPL_spectrum: true
      electron_density_difference: true

resources:
  nproc: 8                              # threads: the cores you reserve
```

| Section | Main keys | |
|---|---|---|
| `program` | `gaussian` or `orca` | all the logs come from it |
| `logfiles` | `path`, `type` (one, or one per step of a multi-step file, in their order; ORCA `! Opt Freq`: `[opt, freq]`), `reference`, `excited_state_number` | |
| `quality_control.checks` | `formula`, `theory`, `nuclear_repulsion`, `charge`, `multiplicity`, `ground_state_optimization`, `solvent` (true: stop), `program_version` (false: warning) | section 6 |
| `output` | `output_path`, `molecule_designated_name`, `layout` (`full`, or `minimal` for supporting information), `if_exists`, `export_json` | |
| `output`, pictures | `image_size`, `image_grid_reduction(_sensitive)`, `camera_views`, `colors`, `isovalues`, `specular`, `renderer` (`vtk` or `povray`) | section 5.2 |
| `output`, spectra | `spectrum_axis`, `spectrum_secondary_axis`, `spectrum_range`, `spectrum_fwhm`, `dipole_convention` | section 5.6 |
| `output.include` | the parts of the report (`molecule`, `wavefunction`, `frequencies`, `reactivity`, `excited_states`, `optimized_excited_states`) | section 5 |
| `logging.level` | `info` (default), `warning`, `error`, `debug` | |
| `resources.nproc` | threads of the run; omitted: the cores allocated by Slurm, else at most 20 | |

Every key, with its default, is in [The YAML configuration file](../configuration.md).

## 4. Running QuChemReport

::: {.site name="run"}
**On the MOLTECH-Anjou cluster** (since 12/12/2026), the shell profile defines the alias
`quchemreport`, which needs no `conda activate` and renders the pictures off screen:

```bash
quchemreport -c report.yaml
# the alias stands for:
# xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py
```

Up to about 20 atoms it can run on the front-end (one QuChemReport at a time there). It then runs in
your SSH session: keep the terminal (MobaXterm...) open until it ends, since closing it, a sleeping
computer or a network cut stops the report. To close the terminal meanwhile, start it with `nohup`
and the full command (the alias does not work after `nohup`; no `tmux` or `screen` on the front-end):

```bash
nohup xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py \
      -c report.yaml > report.out 2> report.err &
```

Otherwise use a Slurm job, which runs on a compute node whether the terminal stays open or not
(follow it with `squeue -u $USER`); an alias does not work in a job script, so give the full command:

```bash
#!/bin/bash
#SBATCH -J report
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8          # = resources.nproc (or leave nproc out)
#SBATCH --mem=48G
#SBATCH --constraint=avx2          # cn05-cn08 have no AVX2: "Illegal instruction"
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
source /etc/profile.d/chemistry.sh
xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py -c report.yaml
```

ORCA 7.0 is the default `orca` of the cluster; ORCA 6.1 is `/applis/orca6.1/bin/orca`. ORCA jobs also
need `--constraint=avx2`.
:::

On another computer, install QuChemReport and its environment first
([Running QuChemReport](../running.md#installing-elsewhere)); the 3D pictures need a display or
`xvfb-run`.

**Time and memory.** The grid computations and the pictures are the long part. Measured on
18/12/2026 with 8 threads, every part on, one report at a time (the reports of this manual): acetone,
8 Gaussian logs: 4 min and 6.2 GiB; acetone, 9 ORCA logs with spin-orbit coupling: 8.5 min and 8.1 GiB;
camphor (27 atoms), opt + freq, TD, optimized S1: 8 min and 7.1 GiB. [6]helicene (42 atoms, 422 basis
functions), opt + 40 singlets + 20 triplets, 15 states shown, no NTO, 4 threads: 17 min and 9.5 GiB.
Each run ends with its peak memory, in
the terminal and `quchemreport.log` (resident memory only: see [Running QuChemReport](../running.md));
reserve `--mem` from it. If a job runs out of memory, lower
`excited_states.selection.max_selected_states` or switch off the MEP.

**Output**, in `<output_path>/<molecule_designated_name>/`:

| File | Content |
|---|---|
| `<name>_full_report.pdf` (`_minimal_`) | the report, and its `.tex` source |
| `img-log<k>-*.png` | the pictures; `k` = rank of the log in the YAML file; `_cam2` = second view |
| `log<k>-UV-*.txt` | the spectra as text |
| `<name>_results.json` | every number of the report, units in the key names (`export_json`) |
| `quchemreport.log` | every message with its time, the values the checks compared, iso-values, selected states, durations, and the provenance (versions, SHA-256 of the logs and of the YAML file) |
| `<yaml file>` | a copy of the YAML file, to make the report again |

**Messages.** The progress goes to the standard output, the rest to the standard error: in a job,
**read the `.err` file first**; empty means no problem.

- `Error:` the program stopped, and says why and what to change (another level of theory, another
  molecule, a wrong key...).
- `Warning:` the report was written, but something is missing or questionable, and the message says
  what and why.
- `Note:` information; nothing is missing.
- `Unexpected error: this is a bug of QuChemReport`: send the message, the YAML file and the logs to
  the developers.

When the folder already holds a report, `if_exists: ask` asks in a terminal and stops a batch job;
`new` writes `<name>_2`, `overwrite` replaces it.

## 5. The report, section by section

The report has up to eleven sections; a section without data or switched off is left out, and the
last two sections say which and why. Values below are those of the acetone and camphor reports.

### 5.1 Molecule, log files, computational details

![Acetone (Gaussian): atom numbers, used in every table and picture, and the ground-state dipole.](figures/fig02_molecule.png){width=55%}

- **Molecule.** Picture with the atom numbers, formula, monoisotopic mass (of the ion, for an ion),
  InChI and SMILES deduced from the reference geometry and charge with RDKit (left out, with the
  reason, when no bond orders fit: radicals, many ions, metals). The ground-state dipole
  (`ground_state_dipole`) is drawn from the origin of the program (Gaussian: centre of nuclear
  charges; ORCA: centre of mass), 1 D = 1 bohr, from - to + as the program prints it
  (`dipole_convention: chemistry` reverses it); for an ion it depends on that origin.
- **Log files.** The calculations in the order of a study, with charge, multiplicity, geometry
  (optimized, or "of OPT.log") and states; then warnings on the structures: optimization not
  converged, imaginary frequencies. When a value comes from another log than the reference (the
  zero-point energy of the ground state, the neutral molecule of ions computed in a solvent), one
  sentence under the table names it, and so does the JSON export (not yet the ground state of a
  state-specific absorption computed alone; the log of the orbitals, when it is not the reference, is
  named in a note).
- **Computational details.** Program and version, method, functional with its dispersion
  correction (`B3LYP + D3(BJ)`), basis set, DFT integration grid (Gaussian 09 does not print its
  default grid: "Gaussian 09 default"), RI approximation (`RIJCOSX`...) and auxiliary basis sets,
  shown but not compared between the log files, solvent (model, solvent, dielectric constant; "unknown"
  when the input asks for a model cclib does not read), SCF criteria; per log: convergence of the
  optimization against its thresholds, nuclear repulsion energy, temperature, excited states read
  and the **printing cutoff of the excitation amplitudes** (section 2).

### 5.2 Orbitals, and how the 3D pictures are drawn

![Frontier orbitals of acetone (Gaussian, PBE0/6-31G(d)); under each picture, the iso-value (bohr$^{-3/2}$) and the share of $\psi^2$ it encloses.](figures/fig03_orbitals.png)

The energy table gives the total energy and the energies of the orbitals of `MO_list` (alpha and
beta rows, and alpha and beta pictures side by side, for an unrestricted calculation; for an
optimized excited state, see 5.8). The pictures
of all the iso-surfaces follow the same rules:

- **Grid.** Every density is computed by QMCkl on a grid of 0.075 bohr around the molecule, from the
  basis set and the MO coefficients of the log (spherical or Cartesian functions up to g, effective
  core potentials). `image_grid_reduction` draws the surfaces on every k-th point; the numbers of the
  report always use the full grid.
- **Iso-values.** One value $\pm c$ for both signs: 0.05 bohr$^{-3/2}$ for orbitals and NTO, kept
  while the surfaces enclose 30-80 % of $\psi^2$; 0.0025 e/bohr$^3$ for density differences,
  transition densities and Fukui functions, kept while they enclose 15-50 % of $|f|$; beyond, the
  value enclosing the bound. The caption gives the value and the share for every picture
  (HOMO above: $\pm 0.0618$, since 0.05 would enclose more than 80 %). A field below $10^{-6}$
  everywhere is drawn as zero. `output.isovalues` changes the rule
  ([decision record](../decisions/2026-12-08-isovalues.md)).
- **Views.** Chosen from the geometry, not from the orientation of the program: atoms spread,
  heteroatoms in front, flat molecules face-on, long axis horizontal; the same view for every
  picture, and the other geometries (ions, excited states) superimposed on the reference first. A
  second view, at about 90$^\circ$, only when one is not enough (`camera_views`).
- **Degenerate orbitals** (within 0.01 eV) are named in the caption and drawn as two equivalent
  combinations seen alike.
- **Rendering.** VTK, or POV-Ray (`renderer: povray`, ray-traced, same scene); colours of every kind
  of surface in `output.colors`.

### 5.3 Molecular electrostatic potential

![MEP of acetone on the 0.001 e/bohr$^3$ surface (Gaussian). Minima (white spheres) and maxima (black) numbered as in the table.](figures/fig04_mep.png){width=45%}

The MEP is computed on the grid and mapped on the 0.001 e/bohr$^3$ density surface (Bader et al.
1987, as used by Politzer and Murray 2002). The colour scale is **fixed**, so that compounds of the
same charge can be compared: $\pm 0.05$ a.u. ($\pm 31$ kcal/mol) for neutral molecules, $\pm 0.20$
a.u. per unit of charge for ions (calibrated on 141 calculations of the laboratory: about 2 % of
the surface of a neutral molecule saturates). Red is negative (lone pairs, $\pi$ systems), blue
positive (acidic hydrogens, $\sigma$-holes), green near zero. An ion has the sign of its charge
everywhere: a cation is all blue, an anion all red.

The **local minima and maxima** on the surface are listed with their value and nearest atom (all of them when equidistant),
$V_{S,min}$ and $V_{S,max}$ in bold. An extremum is kept when a saddle at least 0.5 kcal/mol deep
separates it from any stronger one (topological prominence on the surface mesh), which removes the
shoulders of a stronger site and keeps weak isolated ones ($\sigma$-holes). Equivalent extrema (equivalent
atoms in the molecular graph, values within 0.3 kcal/mol) share one number, marked $\times n$. Acetone:
minimum -36.4 kcal/mol $\times 2$ near O3 (the two lone pairs, 172 pm from O), maxima +19.5 $\times 4$ and +10.9 $\times 2$
on the methyl hydrogens. Extrema on the hidden side are in the table, not numbered in the picture.
The values agree with Gaussian `cubegen` within 0.75 kcal/mol.

### 5.4 Atomic charges, thermochemistry, IR

- **Charges.** For each charge model of the logs (Mulliken; Hirshfeld and CM5 with Gaussian
  `pop=hirshfeld`; Hirshfeld with ORCA), the atoms whose charge departs from the mean by more than
  one standard deviation. Mulliken charges depend strongly on the basis set: O3 of acetone is
  -0.43 e with 6-31G(d), -0.22 e with def2-SVP.
- **Thermochemistry** of the frequency log, as printed by the program (zero-point energy, thermal
  energy, enthalpy, free energy, entropy at its temperature); for `freq_es`, from the energy of the
  excited state. A line under the table gives the conventions these values hold with: ideal gas at
  the temperature and pressure of the log, rigid rotor, rotational symmetry number and the point group
  the program found, the frequency scale factor of the program (usually none), and the vibrational
  entropy, which differs between the programs: harmonic in Gaussian, quasi-RRHO of Grimme (reference 100 cm$^{-1}$) in ORCA 5 and later,
  so that S and G of the two programs differ for a molecule with modes below about 100 cm$^{-1}$. In
  an implicit solvent, G is still that of the gas standard state: the line gives the correction to
  1 mol/L, $RT \ln(cRT/P)$ = 1.89 kcal/mol at 298.15 K and 1 atm, which the report does not add.
  With `thermochemistry_scale_factor` (and `IR_scale_factor` for the IR table) in the YAML file, a third
  column gives the values with the frequencies multiplied by your factor, the vibrational part recomputed
  with the model of the program; the report does not check the factor, and does not apply it to a log the
  program already scaled.
  Two warnings follow when needed, without correcting any value: the geometry is more symmetric
  than the symmetry number the program used (rotations within 0.05 Å; the acetone logs of this
  manual, C2v optimized without symmetry, were found C1 by both programs: S too large by $R \ln 2$,
  G 0.41 kcal/mol too low), and the real frequencies below 100 cm$^{-1}$, whose harmonic entropy is
  unreliable.
- **IR.** The vibrations above 50 km/mol (acetone: C=O stretching, 1861 cm$^{-1}$, 160 km/mol);
  otherwise the most intense one, or a sentence when none is IR-active.

### 5.5 Reactivity: conceptual DFT

From the energies of the neutral molecule (N electrons) and of the single points of the cation and anion
at the same geometry: $A = E(N) - E(N+1)$, $I = E(N-1) - E(N)$, $\chi = (I + A)/2$, $\eta = I - A$,
$\omega = \chi^2/2\eta$, $\Delta N = \chi/\eta$ (Parr, Szentpály, Liu 1999; note that Parr and Pearson
1983 define $\eta = (I - A)/2$). A warning is given when $A < 0$, an anion above the neutral molecule
(acetone, -2.36 eV: no diffuse functions in 6-31G(d)). The table gives $\langle S^2\rangle$ of each ion, 0.75 for a pure
doublet: beyond 0.1 from it (bold, with a warning), the ion is spin contaminated and the indices are approximate
(butadiene cation: 0.77 with B3LYP, 0.88 with Hartree-Fock).

The neutral molecule of each ion is a log of the neutral molecule (charge and multiplicity of the reference) in
the medium of that ion, at the same geometry and orientation, with the same kind of energy: an optimization, a
frequency job or a single point, chosen by the rule of the other roles (section 6). It is usually the reference
itself; with ions in another medium (`checks.solvent: false`) it is the neutral single point in that medium. When
two such logs disagree, the value is not given. When no log fits, the reference is used, with a warning when the
media differ (formaldehyde, gas-phase reference, ions in water, Gaussian 09 SMD: I = 7.129 eV instead of 7.180 eV,
A = 1.190 eV instead of 1.139 eV); this fallback does not check the geometry nor the kind of energy (open point).
The 3D Fukui functions of an ion whose neutral molecule is not the reference and is in another medium than the
orbitals of the pictures are not drawn, with a warning; the others need the usual conditions (orbitals of the three
logs at one geometry, section 2). The cation and the anion are matched separately: with one ion in the medium of
the reference and the other one in another medium, the hardness and the other global indices combine two media
(to be settled).

**Condensed Fukui functions** (`CDFT_indices`) from the Mulliken and Hirshfeld charges of the neutral
molecule and the ions (Yang and Mortier 1986): $f^+$ with the anion, $f^-$ with the cation, and the dual
descriptor $f^+ - f^-$ with both (the neutral molecule of each ion may be a different log, four logs in all),
for every atom up to 20 atoms, otherwise the atoms whose dual descriptor departs by more than one standard
deviation (every atom when none does or without the dual descriptor).
**3D Fukui functions** (`fukui_functions`): finite differences of the densities, $f^+ = \rho_{N+1} -
\rho_N$, $f^- = \rho_N - \rho_{N-1}$ (Parr and Yang 1984), and the dual descriptor (Morell et al.
2005), from the orbitals of the three logs.

![Fukui functions of acetone (Gaussian). f+ and f-: blue = most electrophilic / nucleophilic regions; dual descriptor: blue electrophilic, cream nucleophilic.](figures/fig05_fukui.png){width=85%}

Acetone: the dual descriptor is +0.16 on C2 (electrophilic carbonyl carbon) and -0.15 on O3
(nucleophilic).

### 5.6 Excited states

**Table.** For each selected state: name (S$n$/T$n$, with its rank in the log when singlets and
triplets are mixed), symmetry, wavelength, wavenumber, oscillator strength $f$, rotatory strength
$R$ in the length and velocity gauges (5.7), the charge-transfer indices and the main excitations
(H-1$\to$L...). The indices come from the density difference built from the printed amplitudes:
$\Lambda$, the hole-electron overlap (Peach et al. 2008, eq. 4, over every printed pair with $X+Y$;
small for a charge transfer); $d_{CT}$, the distance between the barycentres of the density increase
and decrease, and $q_{CT}$, the charge transferred (Le Bahers et al. 2011). The density difference
is unrelaxed (Furche and Ahlrichs 2002): beyond about 400-500 pm, a relaxed density can give a
markedly different $d_{CT}$ (Maschietto et al. 2018).

**Selection of the states** (`selection.mode: relevant`, default): the three lowest states of each
multiplicity, even dark; for each band of the absorption spectrum, and of the positive and negative
CD bands, at least 20 % of the largest band (`band_share`), the states making half of it at its
maximum; with spin-orbit coupling, T1 and the triplets within 0.3 eV of S1 coupled to it; the states
of `selection.states`; at most 15 (`max_selected_states`). The note under the table gives the reason
for each state (acetone, Gaussian: S1-S3 lowest, S5 and S7 the bands at 135 and 126 nm).

![Absorption spectrum of acetone (Gaussian, 10 singlets): Gaussian bands of 3000 cm$^{-1}$ FWHM, sticks below; open circles are states too weak to be seen.](figures/fig06_absorption.png){width=45%}

**Spectra.** One Gaussian band per state, FWHM 3000 cm$^{-1}$ (`spectrum_fwhm`), heights from the
oscillator strengths as in Gaussian's technical note on UV/visible plots; main axis in cm$^{-1}$,
eV or nm (`spectrum_axis`), another unit on top; from the lowest computed state, even dark, to the
last visible band (`spectrum_range` to fix it); the spectrum is cut near the last computed state.
The spectra are also written as text files; those of the CD and CPL end with the curve of the
other gauge (`nan` when the log does not give it), so that both can be plotted.

![Acetone (ORCA, TDA): S1 ($n \to \pi^*$, forbidden) and S2 (H$\to$L+1). Density difference (blue: electron, cream: hole), transition density (orange positive, cream negative) and transition dipole.](figures/fig07_states.png){width=80%}

**Density differences** (`electron_density_difference`): excited minus ground state, blue where the
electron goes, cream for the hole: attachment minus detachment densities of the printed amplitudes
$X$ and $Y$, cross terms included. States with the same excitation (S1 and T1, both H$\to$L) look alike.

**Transition densities and dipoles**, side by side for each selected singlet: the density
$\sum (X+Y)\,\varphi_i\varphi_a$, given the sign that matches the transition dipole printed in the
log (the sign of a transition density is arbitrary), and that dipole as a blue arrow (1 e$\cdot$bohr
drawn as 4 bohr, constant thickness, value written in the corner, $\odot$/$\otimes$ for an arrow along the line
of sight, then a second view), or a blue sphere for a forbidden transition; $f = \frac{2}{3}\,\Delta E\,|\mu|^2$ (atomic units). Restricted
triplets have no charge transition density (spin-forbidden). A bright state has
large regions of opposite signs on either side of the molecule; the $n \to \pi^*$ state of acetone has none
(f = 0.000). The report lists the states whose density gives a dipole more than 35 % away from that
of the log: with Gaussian's default printing, S5 of acetone (the brightest, f = 0.16) is 90 % off.
With every amplitude printed (section 2), as in the logs of the examples, no state of acetone or camphor
is listed, and no section of their reports is approximate.

![Natural transition orbitals of acetone S1 and S2 (ORCA): hole and electron of the main pair.](figures/fig08_nto.png){width=85%}

**Natural transition orbitals** (`natural_transition_orbitals.enabled`): the singular vectors of
the printed $X + Y$ (Plasser et al. 2014, eq. 53), hole and electron of the main pairs (`max_pairs`,
`min_weight`), with their weights normalized over all the printed amplitudes, on the orbitals of the TD log itself
(section 2).

**Open-shell references** (e.g. triplet O$_2$): the states have the spin projection of the
reference, named after its multiplicity, with their $\langle S^2 \rangle$, in bold when more than 0.1
from the pure value.

### 5.7 Chirality: CD, magnetic transition dipoles, g

The CD spectrum (and CPL, 5.8) is drawn only when the geometry is chiral, more than 1.5 pm from its
mirror image once superimposed, and a rotatory strength exceeds $0.001 \times 10^{-40}$ cgs; otherwise
the report says why (acetone: superimposable on its mirror image within 0.0007 pm with Gaussian and
0.6 pm with ORCA, whose rotatory strengths up to 0.4 are then numerical noise, as a note says).

![Camphor (Gaussian): CD spectrum, and the $n \to \pi^*$ state S1, whose small electric dipole (blue, 0.049 e$\cdot$a$_0$) and large magnetic dipole (magenta, 1.14 $\mu_B$) give g(length) = 0.10 (g(velocity) = 0.073); the CD is drawn from $R$ (velocity).](figures/fig09_chirality.png){width=85%}

$R$ is given in the length gauge (read by cclib; it depends on the origin of the program) and in
the velocity gauge (computed from the printed velocity and magnetic transition dipoles; origin
independent); when they have opposite signs, the label says "sign uncertain" (frequent with TDA).
The CD and CPL spectra are drawn from $R$ (velocity) for full TD-DFT (or RPA), whose two gauges
converge with the basis, and from $R$ (length) with TDA (or CIS), where $R$ (velocity) is farther from
full TD-DFT, and for any other method; the caption names the gauge and why. When the two gauges give
opposite signs for a band of at least 10 % of the largest (every TDA log tested, 59-100 %; full
TD-DFT 0-7 %), the curve of the other gauge is drawn dashed and the caption says the sign of such
bands is uncertain; for CPL, when the emitting state has opposite signs in the two gauges.
The magnetic transition dipole is drawn in magenta, oriented so that $R > 0$ when the two arrows
make an acute angle; 1 $\mu_B$ is drawn as 4 bohr like 1 e$\cdot$bohr, i.e. magnified $2/\alpha = 274$
times, so that the picture is quantitative: $g = 4R/D$ = (4/274) $\times$ (projection of the magenta arrow
on the blue one) / (length of the blue one), i.e. $g$(length). The label also gives $g$(velocity) =
$4R$(velocity)$/D$(velocity), $D$(velocity) $= |p|^2/\Delta E^2$ from the velocity transition dipole
$p$ (atomic units), which does not depend on the origin. Camphor S1: $R$ = 4.06 (length) and 4.87
(velocity), $f$ = 0.0003, $g$ = 0.10 (length) and 0.07 (velocity).

### 5.8 Optimized excited states: emission

For an `opt_es` log the energy table gives two values: the ground state at the excited-state
geometry, and the optimized state itself (SCF energy plus its excitation energy); their difference
is the vertical emission. The table of the emitting state has the columns of 5.6 (acetone S1, ORCA:
384 nm, f = 0.001; T1: 530 nm).

A second table gives, for each optimized state, the energies to compare with an experiment (here acetone,
Gaussian, PBE0/6-31G(d), gas phase):

| State | Vertical absorption | Adiabatic | 0-0 | Vertical emission | Stokes shift | $k_r$ | $\tau_r$ |
|---|---|---|---|---|---|---|---|
| S1 | 4.456 eV (278 nm) | 3.964 eV | 3.905 eV | 3.122 eV (397 nm) | 1.334 eV | 3.0 $\times$ 10$^5$ s$^{-1}$ | 3.4 µs |
| T1 | 3.733 eV (332 nm) | 3.188 eV | not given | 2.093 eV (592 nm) | not given | not given | not given |

- **Adiabatic**: the excited state at its own optimized geometry minus the ground state at its geometry: a converged
  optimization of the ground state in the medium and at the level of theory of the excited state (with several media,
  each state gets the one of its medium), not a frequency job at that point; an optimization that did not converge is
  left out. With an imaginary frequency at that geometry, or two such optimizations more
  than 10$^{-6}$ hartree apart without one marked `reference: true`, the adiabatic and 0-0 energies are not given.
- **0-0**: the adiabatic energy plus the difference of the harmonic zero-point energies, as the programs computed them
  (the caption gives their frequency scale factors when one is not 1). It needs the
  frequencies of both states, without any imaginary one and with the same scale factor: add a `freq_es` log at the
  geometry of the `opt_es` log. The ground-state zero-point energy comes from a frequency log with the scale factor
  of the excited state (two logs that do not print it count as having the same one); when two such logs differ by
  more than 10$^{-6}$ hartree, the 0-0 energy is not given, unless one is marked `reference: true`. The zero-point
  energy of the excited state is the first one found among the logs of that state, whatever their type (a
  `freq_es` log is expected): a log without it is skipped, and a different scale factor or an imaginary mode on
  that log refuses the 0-0 energy even when a later log would give it (open point of the
  [decision record](../decisions/2026-12-20-reference-roles.md)).
  This is the energy to compare with the origin of the emission and absorption bands.
- **Stokes shift**: vertical absorption minus vertical emission, for excited singlets. It approximates the distance
  between the maxima of the two bands.
- **Fluorescence rate** $k_r$ and **radiative lifetime** $\tau_r = 1/k_r$, for excited singlets: the formula of the
  phosphorescence (5.9), $k_r = 0.6670\,f\,\tilde\nu^2$ s$^{-1}$, with the $f$ and $\tilde\nu$ of the vertical emission and a
  refractive index of 1. An experiment gives $k_r = \Phi/\tau$ from the fluorescence quantum yield $\Phi$ (integrating
  sphere) and the measured lifetime $\tau$. Two significant digits: Gaussian prints $f$ with four decimals, that is 7 % for
  acetone ($f$ = 0.0007).
- With S1 and T1 both optimized, the **adiabatic S1-T1 energy** is given under the table (acetone: 0.776 eV).

A missing value is replaced by a dash, and its reason is given under the table: the report does not combine full TD-DFT
with TDA, two media, or two geometries of the same state. S1 is the lowest singlet at each geometry: a change of its
character between the two geometries is not detected.

![Left: emission density difference of acetone S1 (ORCA), ground minus excited state at the S1 geometry: blue where the electron goes back. Right: CPL spectrum of camphor S1 (Gaussian), from $R$ (velocity); g(length) = 6.8 $\times$ 10$^{-3}$, g(velocity) = 7.0 $\times$ 10$^{-3}$.](figures/fig10_emission.png){width=80%}

The emission density difference is drawn **ground minus excited** state, so its colours are the
reverse of the absorption picture of the same transition; the transition density and dipole of the
emitting state are drawn as in 5.6. Emission and CPL spectra use the same bands as absorption.
Emission is vertical, without vibronic structure.

**In a solvent, one more calculation.** A vertical transition is faster than the reorientation of the solvent: only its
electrons follow (non-equilibrium). The geometries, the frequencies, the adiabatic and the 0-0 energies are in equilibrium. Gaussian
and ORCA choose these regimes by default, so that the optimization of S1 gives its emission energy **in equilibrium**, which is not
the one of the fluorescence: for butadiene in water, 4.68 instead of 5.09 eV (Gaussian), 5.03 instead of 5.63 eV (ORCA).
Add a TD single point at the geometry of S1, with the same solvent, and declare it `td_es`:

```
Gaussian:  #p PBE1PBE/6-31G(d) scrf=(solvent=water) td=(nstates=3) geom=check guess=read     (checkpoint of OPT_ES1)
ORCA:      ! PBE0 def2-SVP CPCM(water)     %tddft nroots 3 end     * xyzfile 0 1 OPT_ES1.xyz
```

```yaml
  - path: TD_ES1.log
    type: td_es
    excited_state_number: 1
```

The vertical emission, the Stokes shift, the fluorescence rate and the emission spectrum are then those of this log. It must be at the geometry of the `opt_es` log (the report stops otherwise, and also when a log of an excited-state type is at the geometry of the ground state: a TD there is the absorption, type `td`). Without it,
the report gives the emission in equilibrium, says so, and leaves the Stokes shift out: the absorption of a `td` log is out of
equilibrium. The regime is read in each log (Gaussian does not print it with `#t`: use `#p` or `#`). In the gas phase this log is
not needed.

**The solvent responding to the state (Gaussian).** In the linear response above the solvent follows the transition density,
not the density of the excited state: the change of the dipole of the molecule does not polarize it. Gaussian has two
state-specific schemes, in which the solvent responds to the density of the state: the corrected linear response (cLR,
`scrf=(pisalr,...)` or `CorrectedLR` in Gaussian 16) and the external iteration (`scrf=(externaliteration,...)`). Each gives a
total energy of the state, and the report puts each scheme in its own row of the table, column *Solvent* (LR, cLR, ext. it.),
never mixed with another. The emission is the excited state in equilibrium at its geometry minus the **ground state in the
solvent frozen by it**, a single point of type `sp_es`. The cycle of the Gaussian documentation (gaussian.com/scrf,
acetaldehyde in ethanol, B3LYP/6-31+G(d,p)), cLR, after the optimization and the frequencies of S0 and S1:

```
TD_cLR      #p ... td=(nstates=6,root=1,noneqsolv) scrf=(pisalr,solvent=ethanol) iop(10/74=10) geom=check guess=read  (S0 geometry)
TD_ES1_cLR  #p ... td=(nstates=6,root=1,eqsolv) scrf=(pisalr,solvent=ethanol,read) iop(10/74=20) geom=check guess=read  (S1 geometry)
                   NonEq=save                                                     (after the blank line of the molecule)
--Link1--
SP_ES1_cLR  #p ... scrf=(solvent=ethanol,read) geom=check guess=read
                   NonEq=load NoneqPartition=DynamicInertial
```

```yaml
  - path: TD_cLR.log
    type: td
  - path: ES1_cLR.log          # the two steps above in one file
    type: [td_es, sp_es]
    excited_state_number: 1
```

`NoneqPartition=DynamicInertial` is needed: without it (Gaussian 09, default partition of the solvent) the emission is 0.05 eV too low (3.050 instead of 3.097 eV), without a message. The external iteration writes the
frozen solvent with `NonEq=write` in its TD at the S1 geometry and reads it in the single point with `NonEq=read`. Keep each
`sp_es` in the file of its TD (Link1): nothing in a separate single point says which state froze its solvent, and with both
schemes at one geometry in separate files the report gives no emission. A single point in equilibrium (the `NonEq` line
forgotten) gives no emission either, with the reason. The values found for acetaldehyde, with those of the documentation:

| Solvent | Vertical absorption | Vertical emission |
|---|---|---|
| LR | 4.377 eV (4.3767) | 3.221 eV |
| cLR | 4.360 eV (4.3603) | 3.097 eV (3.09) |
| ext. it. | 4.465 eV (4.47) | 3.130 eV (3.13) |

No fluorescence rate in these rows: the oscillator strength is that of the linear response. The excitation energies printed in
an external-iteration log are those of its last cycle, in the field of one state: the report does not draw them as a spectrum.
These schemes are read in Gaussian logs only (Gaussian 09 D.01 tested).

**Comparing the emission spectrum with an experiment.** The curve is the molar coefficient of stimulated emission
$\epsilon_{em}$, in L mol$^{-1}$ cm$^{-1}$: the equivalent of the absorption coefficient for the emission, on the same scale.
A measured spectrum is converted to this unit with the fluorescence quantum yield $\Phi$ (integrating sphere), the lifetime
$\tau$ and the refractive index $n$ of the medium (Sperber et al. 1988, eq. 1, written in wavenumbers):

$$\epsilon_{em}(\tilde\nu) = \frac{N_A}{1000 \ln 10}\,\frac{\Phi}{\tau}\,\frac{g(\tilde\nu)}{8\pi c\,n^2\,\tilde\nu^2}$$

with $N_A$ in mol$^{-1}$, $c$ in cm s$^{-1}$, $\tau$ in s, $\tilde\nu$ in cm$^{-1}$, and $g(\tilde\nu)$ the measured spectrum in **photons per
cm$^{-1}$**, divided by its area. The quantum yield alone is not enough: $\Phi/\tau$ is the radiative rate $k_r$.

- A spectrometer records photons per nm: multiply by $\lambda^2$ to get photons per cm$^{-1}$ (by $\lambda^3$ from a spectrum in energy
  per nm), before the normalization.
- The curve is not the shape seen on the instrument: photons per nm are $\tilde\nu^4 \epsilon_{em}$, whose maximum is at a shorter
  wavelength (acetone S1, width 3000 cm$^{-1}$: 4 nm).
- The CPL curve is $\Delta\epsilon_{em}$, left minus right; divided by the emission curve it gives $g$ (with
  $R$ (velocity), within the difference of the dipole strengths of the two gauges: camphor 6.8 for 7.0 $\times$ 10$^{-3}$).
- The calculation takes $n = 1$ and $f$ from the program, so the comparison of the heights is that of the radiative rates.

### 5.9 Spin-orbit coupling and phosphorescence (ORCA)

With `dosoc true` in a TD calculation the report gives the couplings $|\langle T_n|H_{SO}|S_m\rangle|$
(cm$^{-1}$, norm over the three $M_S$ components) between the first triplets and S0-S3, and a
Jablonski-Perrin diagram of the vertical states with the couplings of the intersystem crossings
from S1 (triplets below S1 + 0.3 eV) and from T1 to S0. The couplings follow El-Sayed's rules:
acetone $\langle T_1|H_{SO}|S_1\rangle$ = 0.0 cm$^{-1}$ (both $n \to \pi^*$), $\langle T_2|H_{SO}|S_1\rangle$ = 41.3
cm$^{-1}$. The diagram shows the allowed channels, not their rates.

![Acetone (ORCA 7.0): Jablonski-Perrin diagram at the ground-state geometry, and phosphorescence spectrum of T1 at its optimized geometry.](figures/fig11_soc.png){width=85%}

For a T1 optimization with `dosoc true` (`opt_es`), the **phosphorescence**: energy, wavelength,
oscillator strength to S0 and radiative rate of the three sublevels of T1, $k_r = 0.6670\,f\,\tilde\nu^2$
s$^{-1}$ ($\tilde\nu$ in cm$^{-1}$; Strickler and Berg 1962, refractive index 1: in a medium of index $n$
the rate is $n^2$ times larger), and their mean (sublevels in thermal equilibrium) with its inverse,
the **radiative** lifetime; the measured lifetime is shorter (non-radiative decay is not computed).
The phosphorescence spectrum is the molar coefficient of stimulated emission of T1 (5.8), the mean of the three sublevels like
the rate; the absorption S0 $\to$ T1 is three times larger, as it adds them.
Acetone T1: 530 nm, mean radiative rate 95.8 s$^{-1}$, radiative lifetime 10.4 ms. Gaussian does not
compute these couplings.

### 5.10 Coordinates, status of the sections, provenance, JSON export

The **atomic coordinates** (pm) of the reference, then of each geometry that differs from it
(optimized ions or excited states); calculations at the same geometry share a table. All the
lengths of the report are in pm.

Every report ends with the **status of each section**: *computed*; *approximate* (in the report, with
the limit given, e.g. incomplete printed amplitudes); *unavailable* (not possible with these logs:
no MO coefficients, no single point of an ion, achiral geometry, not enough memory...); *not
requested*; *failed* (an error of QuChemReport: report it). Then the **provenance**: QuChemReport
commit, versions of cclib and the libraries, threads, SHA-256 of every log and of the YAML file.
`export_json` writes every number of the report, with the section status, in `<name>_results.json`.

## 6. The checks

Before any computation, QuChemReport compares the logs, every step of a multi-step file included.
A failed check stops the program with the value of each log and what to change; the values compared
are written in `quchemreport.log` even when the check passes. A check switched off in
`quality_control.checks` lets a mixture through: the report then combines what it was given.

| Compared | How | When they differ | Key (default) |
|--------------|-------------------------------------------|---------------------|-------------------------|
| Program | as cclib names it | stop; a warning when it is not `program`, or not Gaussian or ORCA | — |
| Program version | full version (ORCA 7.0.0 $\neq$ 7.0.1; Gaussian revision); a step without version takes that of its file | warning, or stop | `program_version` (false) |
| Medium | solvent, solvation model and dielectric constant, or gas phase | stop, or warning | `solvent` (true) |
| Molecule | formula without the charge | stop | `formula` (true) |
| Level of theory | functional with its dispersion correction, or the method of a log without a functional (HF, MP2, CCSD(T); MP2 and RI-MP2 are not told apart); basis set: number of basis functions, printed basis set (exponents and coefficients), and its name when a log does not print it | stop | `theory` (true) |
| Conformer | ground-state logs (optimized excited states left out): nuclear repulsion energy within $5 \times 10^{-6}$ (relative), then RMSD $\leq$ 0.01 Å after superposition by rotation; the mirror image is named | stop | `nuclear_repulsion` (true) |
| Charge, multiplicity | logs other than single points; all single points: stop | stop | `charge`, `multiplicity` (true) |
| Ground state | at least one `opt` or `freq` | stop | `ground_state_optimization` (true) |
| Reference | at most one `reference: true`, on a log of type `opt` or `freq` without `opt_es`, `freq_es`, `td_es` or `sp_es` (the geometry and pictures of the report, usually the zero of the adiabatic and 0-0 energies and the N-electron energy of the ions); without it, the `[opt, freq]`, `opt` or `freq` entry, and the ground-state logs of its charge and multiplicity with one nuclear repulsion energy and one medium | stop | — |

**Why these thresholds and defaults.**

- *Conformer.* The nuclear repulsion energy does not depend on the orientation: a rotated copy of a
  geometry changes it by up to $1.3 \times 10^{-6}$ (coordinates rounded to $10^{-5}$ Å), a 0.001 Å
  change of one bond length by $1.6 \times 10^{-5}$ or more. It is the same for a geometry and its
  mirror image: a TD of CHFClBr computed on the other enantiomer passed this test with rotatory
  strengths of opposite sign, hence the superposition, which also separated the one pair of distinct
  conformers (out of 1094, 13 flexible molecules) that had the same nuclear repulsion energy.
  A log of the same conformer whose atoms are listed in another order is put in the order of the
  reference (atoms matched through the bonds), with a note.
- *Reference.* With the cation single point as reference, acetone S1 had an adiabatic energy of
  -5.471 eV and a 0-0 wavelength of -224 nm (3.964 eV and 317 nm from the optimization). Two
  ground-state logs at the same point are equivalent within 10$^{-6}$ hartree: the same kind of job with
  the same settings agrees below 10$^{-8}$, an ORCA optimization and a single point differ by 5 $\times$ 10$^{-6}$ to
  7 $\times$ 10$^{-5}$ (0.14 to 1.98 meV, noise of the final COSX integration under other SCF settings)
  ([decision record](../decisions/2026-12-20-reference-roles.md)).
- *Medium, stop by default.* The CDFT indices and Fukui functions combine the reference with its
  ions: formaldehyde with a gas-phase reference and ions in water has I shifted by the
  solvation energy of the neutral molecule (-0.05 to -0.15 eV), A by its opposite, and Fukui functions changed more
  than by the solvent itself ([decision record](../decisions/2026-12-04-solvent-consistency.md)).
  A solvation model that cclib does not read (Gaussian `scrf=dipole`, ORCA `COSMORS`) gives an
  "unknown" medium and a warning: check the log.
- *Program version, warning by default.* The reports of acetone with ORCA 6.1 and 7.0 agree within
  numerical noise except the spin-orbit couplings (phosphorescence lifetime 0.4 % apart); a newer
  version may change a default, so the warning lists the version of each log.

**Then, while the report is made**, warnings or flags in the report (the report is written; the
message says what is missing):

- optimization not converged, imaginary frequencies (log files section, and the table of 5.4);
- the last step of a file without normal termination: ignored;
- `excited_state_number` not among the states of its log: no emission part for that log;
- printed amplitudes incomplete or missing (ORCA `tda false`): densities flagged approximate, or
  left out (5.6);
- a single point in another orientation than the reference: its Fukui functions are left out;
- a TD without its own orbitals, or with them at another geometry or orientation than the reference: its density
  differences, transition densities, NTO, $\Lambda$, $d_{CT}$ and $q_{CT}$ are left out, its table and spectra kept;
- $A < 0$, spin contamination of the ions or of the reference (5.5); of the states of an open-shell reference, in bold (5.6);
- not enough memory for a grid (MEP, density differences): the part is left out, with its status.

QuChemReport does not judge the method: whether the functional, basis set, solvent model or number
of states suit the molecule is for the user to decide.

## 7. Limits

The full list is in [Capabilities and limits](../capabilities.md); the values known to be wrong are
in [Known errors](../known_errors.md).

- **One molecule, one conformer per report.** No Boltzmann average over conformers, no comparison
  of molecules.
- **Programs.** Gaussian and ORCA are tested; other programs read by cclib are accepted untested:
  check their reports against the logs. Outside the laboratory installation, cclib must include the
  changes made for QuChemReport ([README](../../README.md#requirements)).
- **Only what is printed.** Density differences, transition densities, NTO, $\Lambda$, $d_{CT}$ and
  $q_{CT}$ come from the printed amplitudes: approximate with the default printing (section 2).
  With ORCA, full TD-DFT (`tda false`) prints weights only: no densities for these states.
- **Unrelaxed densities.** The density differences do not include orbital relaxation; for long-range
  charge transfer (above about 400-500 pm) a relaxed density can give a different $d_{CT}$.
- **Origin dependence.** $R$ (length gauge), the magnetic transition dipoles and the dipole moment
  of an ion depend on the origin chosen by the program; $R$ (velocity gauge) does not, and the CD and
  CPL spectra use it for full TD-DFT. With TDA the two gauges can disagree, even in sign, and the
  spectra keep $R$ (length), the closer to full TD-DFT.
- **Spectra.** Vertical transitions broadened by one Gaussian width: no vibronic structure, no
  solvent broadening; nothing above the last computed state. Emission from one optimized state
  per log, no analysis between several optimized states.
- **Spin-orbit coupling and phosphorescence**: ORCA only. **Open-shell references**: only the states
  with the spin projection of the reference (no spin-flip).
- **Rates.** Radiative rates only (refractive index 1); no intersystem crossing or internal
  conversion rates.
- **CDFT.** Vertical ions at the neutral geometry; without diffuse functions $A$ can come out
  negative (5.5).
- **Selection of the states.** Its thresholds were calibrated on four molecules (acetone, CHFClBr, a
  dye, [6]helicene); `selection.states` adds any state.
- **Not shown yet.** NMR (`type: nmr` is accepted, the section is not written).
- **Size.** Memory and time grow quickly with the molecule (MEP and grids; section 4); the pictures are
  rendered in software. The report is in English only.
