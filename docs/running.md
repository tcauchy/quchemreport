# Running QuChemReport

## On the MOLTECH-Anjou cluster

QuChemReport is installed in `/applis/quchemreport`, with its Python environment in
`/applis/conda_envs/quchemreport`. The shell profile of the cluster defines the alias
`quchemreport` (`python /applis/quchemreport/cli.py`), which needs that environment:

```bash
conda activate /applis/conda_envs/quchemreport
quchemreport -c report.yaml
```

The 3D pictures are rendered off-screen. Without a graphical display (ssh without X, batch
jobs), run it through a virtual display:

```bash
xvfb-run -a python /applis/quchemreport/cli.py -c report.yaml
```

The grid computations (orbitals, MEP, densities) are the long part: a few minutes for a small
molecule, much more for large ones with the MEP and the Fukui functions. For those, use a
batch job and set `resources.nproc` to the number of cores you reserve:

```bash
#!/bin/bash
#SBATCH -J report
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --constraint=avx2
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
source /etc/profile.d/chemistry.sh
xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py -c report.yaml
```

Keep `--constraint=avx2`: on the nodes without AVX2 (cn05 to cn08, Xeon E5-2630 v2) the program
dies at the first picture with `Illegal instruction` (see [Troubleshooting](troubleshooting.md)).

## Output

The report and its pictures are written in `<output_path>/<molecule_designated_name>/`:

- `<name>_<verbosity>_report.pdf`: the report (and its `.tex` source; named
  `<name>_<verbosity>_report.txt.pdf` until 07/12/2026);
- `img-log<k>-*.png`: the pictures, `k` being the number of the calculation in the YAML file
  order (1 for the first); `_cam2` pictures are second points of view;
- `log<k>-UV-*.txt`: the spectra as text (wavenumber, wavelength, epsilon);
- `quchemreport.log`: every message of the run (progress, notes, warnings, errors, the details of
  `logging.level: debug` and the messages of cclib), each with its time and level, whatever
  `logging.level` shows in the terminal. The details include the values the checks compared
  (nuclear repulsion energies, RMSD after superposition, distance to the mirror image), the grids
  (size, memory), the iso-values of every picture, the excited states selected and why, the range
  of the spectra, the pdflatex and POV-Ray commands, and the duration of every step. It is replaced at each run in the folder; it does not
  count as a previous report for `output.if_exists`. It starts with the provenance of the run
  (QuChemReport commit, versions and hashes of the libraries, threads, SHA-256 of every log file and
  of the YAML file);
- a copy of the YAML file, so that the report can be made again (replaced at each run; it does not
  count as a previous report either).

The terminal shows the progress on the standard output: reading of the log files, conformity
tests, computations, pictures, report. The warnings (`Warning:`, something is missing from the
report), the notes (`Note:`) and the errors go to the standard error. A test that fails stops
the program with an explanation (see [Troubleshooting](troubleshooting.md)).

**In a Slurm job, read the `.err` file** after each report: with `--output` and `--error` as in
the script above, the progress is in `report-<job>.out` and the errors, warnings and notes in
`report-<job>.err`. An empty `.err` file means no problem. The same messages are in
`quchemreport.log`, beside the report, with all the details; an error in the YAML file, found
before the folder of the report is known, is only in the `.err` file. A report can be written although
something is missing from it (a `Warning:` says what and why), and a job that stops at once
gives its reason there (`Error: ...`). Without `--error`, Slurm writes both in the `.out` file.

## Installing elsewhere

QuChemReport needs Python 3.12 with NumPy, SciPy, pydantic, PyYAML, cclib (with the two
changes not yet released: core electrons of effective core potentials, PR #1972, and dispersion
model, PR #1973), RDKit, QMCkl (Python bindings), Mayavi with
VTK, matplotlib, pylatex, and a LaTeX distribution with `pdflatex`.
