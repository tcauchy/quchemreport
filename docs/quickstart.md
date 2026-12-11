# Quick start: from your log files to a report

For a chemist who already has Gaussian or ORCA results on one molecule and wants the QuChemReport
PDF. Five steps; each links to the page with the details. The commands are those of the
MOLTECH-Anjou cluster; on another machine, install QuChemReport first
([Running QuChemReport](running.md#installing-elsewhere)) and replace `/applis/...` by your paths.

## 1. Check your log files

QuChemReport reports one molecule, from several calculations that it checks against each other.
Before writing anything, check that your logs satisfy these four conditions; otherwise the program
stops (or leaves out a part of the report) and tells you why.

1. **Every calculation finished normally** (Gaussian: `Normal termination` at the end of the log;
   ORCA: `****ORCA TERMINATED NORMALLY****`).
2. **One program, one level of theory**: all Gaussian or all ORCA, with the same functional, the
   same dispersion correction, the same basis set, and the same solvent model (or all in the gas
   phase).
3. **One ground state optimization that printed its orbitals**: Gaussian `pop=full gfprint` in the
   route; ORCA `Print[ P_Basis ] 2` and `Print[ P_MOs ] 1` in `%output`. It is the *reference*:
   the molecule, the orbitals and the MEP are drawn from it. Without the orbitals the numbers are
   still reported, but the pictures are skipped with a warning.
4. **The other calculations at the optimized geometry, in the same orientation**: Gaussian
   `geom=check guess=read` from a copy of the optimization checkpoint; ORCA `* xyzfile` on the
   `.xyz` written by the optimization.

What each part of the report needs:

| You want | Calculation to provide | YAML `type` |
|---|---|---|
| molecule, energies, orbitals, MEP, charges | ground state optimization (the reference) | `opt` |
| thermochemistry, IR spectrum, check that the geometry is a minimum | frequencies (or one `Opt Freq` job) | `freq` (or `[opt, freq]`) |
| conceptual DFT indices, Fukui functions | single points of the cation and of the anion at the optimized geometry | `sp` (one entry each) |
| absorption and CD spectra, transitions, density differences, NTO, charge-transfer indices | vertical excited states (TD-DFT), singlets and/or triplets | `td` |
| emission and CPL spectra | optimization of the emitting excited state (S1 or T1) | `opt_es` + `excited_state_number` |
| spin-orbit couplings, Jablonski diagram, phosphorescence (ORCA only) | TD and T1 optimization with `dosoc true` | `td`, `opt_es` |

The keywords to ask for, with complete example inputs, are in
[Preparing the calculations](calculations.md). Two points are often missed:

- **ORCA full TD-DFT** (`tda false`): ORCA 6.1 does not print the signed amplitudes, so the report has
  the spectra but no density differences, NTO or charge-transfer indices for those states. Keep the
  default TDA.
- **`excited_state_number`** counts *all* the excited states of the `opt_es` log, singlets and
  triplets together, in increasing energy: 1 in the usual cases, but S1 of a job that also
  computes the triplets is 2 or more ([The YAML configuration file](configuration.md#logfiles-required)).

## 2. Write the YAML file

Work in a folder of your own, next to your logs or above them. Copy the commented example and
change only what follows; every other key keeps a sensible default (all the sections of the
example must stay in the file, even the ones you switch off).

```bash
mkdir -p ~/reports/my_molecule && cd ~/reports/my_molecule
cp /applis/quchemreport/example.yaml report.yaml
```

**a. Program and log files.** Paths are relative to the folder where you will run the command.
Exactly one entry has `reference: true`.

```yaml
program: gaussian            # or orca

logfiles:
  - path: "calc/OPT.log"
    type: opt
    reference: true
  - path: "calc/FREQ.log"
    type: freq
  - path: "calc/SPplus.log"   # cation, same geometry
    type: sp
  - path: "calc/SPminus.log"  # anion, same geometry
    type: sp
  - path: "calc/TD.log"
    type: td
  - path: "calc/OPT_ES1.log"  # optimized S1
    type: opt_es
    excited_state_number: 1
```

Remove the entries you do not have. A log that holds several jobs (Gaussian `--Link1--`, ORCA
`$new_job`) is one entry; give it the list of its types, e.g. `type: [opt, freq]`.

**b. Where the report goes.**

```yaml
output:
  output_path: "./output"
  molecule_designated_name: "my_molecule"   # name of the folder and of the PDF
  if_exists: new                            # see below
```

`if_exists: ask` (the value of the example) asks in a terminal what to do when the folder already
holds a report, but **stops a batch job**: in a Slurm job use `new` (a new folder `my_molecule_2`...)
or `overwrite`.

**c. The parts of the report.** In `output.include`, the parts that cost time are off in the
example; switch on those you have the logs for:

| Key in `output.include` | Switch on when you have |
|---|---|
| `reactivity.CDFT_indices` | the cation and anion single points (indices and condensed Fukui functions, no grid) |
| `reactivity.fukui_functions` | the same, with their orbitals (3D Fukui functions and dual descriptor) |
| `excited_states.natural_transition_orbitals.enabled` | a TD log (pictures of the NTO) |
| `optimized_excited_states.*` | an `opt_es` log (`transitions`, `emission_spectrum`, `CPL_spectrum`, `electron_density_difference`) |

The MEP map (`wavefunction.MEP_maps`) is on in the example; it is the part that needs the most
memory for a large molecule. Every key is explained in [The YAML configuration file](configuration.md).

**d. Threads.** `resources.nproc` = the number of cores you reserve in step 3.

A wrong or misspelt key stops the program at once, before any computation, with the name of the
key and the closest correct one: fix it and run again.

## 3. Run it

The pictures need a display: on the cluster, always run through `xvfb-run`. Above about 20 atoms,
use a Slurm job. Save this as `report.sh` in the folder of `report.yaml`:

```bash
#!/bin/bash
#SBATCH -J report
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --constraint=avx2
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
source /etc/profile.d/chemistry.sh
xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py -c report.yaml
```

```bash
sbatch report.sh
```

- Keep `--constraint=avx2`: on the nodes without AVX2 the program dies at the first picture with
  `Illegal instruction`.
- Set `resources.nproc` to the value of `--cpus-per-task`.
- The memory and the time grow with the size of the molecule and with the number of excited states
  shown. Two measured cases (4 threads), to size the request, not a rule:

  | Molecule and logs | Time | Peak memory |
  |---|---|---|
  | camphor (27 atoms), Gaussian opt + freq, TD, optimized S1, MEP | 10 min | not measured |
  | [6]helicene (42 atoms, 422 basis functions), opt + TD 40 singlets + TD 20 triplets, 15 states shown, no NTO | 2 h 04 | 40.8 GiB |

  Larger molecules or more states selected need more; if a job runs out of memory, lower
  `excited_states.selection.max_selected_states` or switch off the MEP.

A molecule of up to about 20 atoms can run directly on the front-end, even with every part of the
report; only one QuChemReport at a time there (`pgrep -af '^[^ ]*python[^ ]* .*quchemreport/cli\.py'` prints nothing
when none is running):

```bash
conda activate /applis/conda_envs/quchemreport
xvfb-run -a python /applis/quchemreport/cli.py -c report.yaml
```

## 4. Check the run

1. **Read the `.err` file** of the job (`report-<job>.err`). Empty: no problem.
   - `Error: ...`: the program stopped; the message says why (a log at another level of theory,
     another molecule, an unfinished calculation, a wrong key...).
   - `Warning: ...`: the report was written, but a part is missing, and the message says which
     and why (no orbitals in a log, MEP skipped, no amplitudes for NTO...).
   - `Note: ...`: information; nothing is missing.
   - `Unexpected error: this is a bug of QuChemReport`: send the message, the YAML file and the
     log files to the developers.

   Each message is explained in [Troubleshooting](troubleshooting.md).
2. **Open the report**: `output/my_molecule/my_molecule_full_report.pdf`.
3. **Keep the folder as it is**: beside the PDF are `quchemreport.log` (every message, the values
   the checks compared, and the provenance: QuChemReport version, library versions, checksums of
   your logs and of the YAML file), a copy of the YAML file to make the report again, the pictures,
   the spectra as text, and `my_molecule_results.json` with every number of the report.

## 5. Read the report

[The report](report.md) describes each section, the conventions (units, signs, iso-values, dipole
direction) and how to read the pictures. What QuChemReport does not do, and the known limits, are in
[Capabilities and limits](capabilities.md); the values known to be wrong are in
[Known errors](known_errors.md). Check these two pages before using a number in a paper.

To learn the whole chain on a small example, from the calculations to the report, follow the
[tutorials](tutorials/README.md).
