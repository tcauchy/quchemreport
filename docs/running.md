# Running QuChemReport

## On the MOLTECH-Anjou cluster

QuChemReport is installed in `/applis/quchemreport`, with its Python environment in
`/applis/conda_envs/quchemreport`. Since 12/12/2026 the shell profile of the cluster
(`/etc/profile.d/chemistry.sh`) defines the alias `quchemreport`, which needs no
`conda activate` and renders the 3D pictures off screen through a virtual display:

```bash
quchemreport -c report.yaml
# the alias stands for:
# xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py
```

An alias is not expanded in a job script: there, give the full command (script below).

The grid computations (orbitals, MEP, densities) are the long part: a few minutes for a small
molecule, much more for large ones with the MEP and the Fukui functions. For those, use a
batch job; `resources.nproc` can be left out (the run then uses the cores reserved with
`--cpus-per-task`), or set to that number:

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

Keep `--constraint=avx2`: on the nodes without AVX2 (cn05 to cn08, Xeon E5-2630 v2) the program
dies at the first picture with `Illegal instruction` (see [Troubleshooting](troubleshooting.md)).

**Memory.** At the end of every run, the terminal and `quchemreport.log` give its peak memory, e.g.
`Peak memory: 12.6 GiB`; with
`logging.level: debug` each step also gives the peak so far, to see which part raises it. Reserve
`--mem` from that line for a comparable molecule and YAML file, with a margin (POV-Ray and pdflatex, not
counted, take less than 0.2 GiB). It counts resident
memory only: on a node that swaps, the need is larger and the run slower. Measured on 14/12/2026
(4 threads, gn03): [6]helicene (42 atoms, 422 basis functions, 40 singlets and 20 triplets, 15 states
shown, no NTO) 23 min and 12.6 GiB; camphor (27 atoms, every part, NTO included, small pictures)
12 min and 13.8 GiB resident, 16.2 GiB with what the node swapped. The peak is not in the PDF nor in
the JSON file: it describes the machine, not the molecule.

## Output

The report and its pictures are written in `<output_path>/<molecule_designated_name>/`:

- `<name>_<layout>_report.pdf`: the report (and its `.tex` source), `layout` being `full` or
  `minimal` (`<name>_<verbosity>_report.pdf` until 10/12/2026, `..._report.txt.pdf` until 07/12/2026);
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

The results depend on the versions of the libraries (CONTRIBUTING.md section 5): the files below
reproduce the environment of the reference reports and of the snapshot tests (linux-64, checked on
08/12/2026 by a solve of `environment.yml` and an installation of QuChemReport in a separate
environment; a full installation on a clean machine is still to be done, audit point C1 d).

1. **Python environment** (conda, conda-forge only):

       conda env create -f environment.yml        # direct dependencies, pinned
       conda activate quchemreport

   or, for exactly the packages of the laboratory: `conda create -n quchemreport --file
   environment-lock-linux-64.txt`, then the `pip` lines of `environment.yml`. cclib is installed from
   the fork of the maintainer, tag `quchemreport-2026-12-18` (the release of cclib lacks fixes that
   QuChemReport needs; the code is that of the cluster's cclib). Open Babel is in the environment
   although QuChemReport does not use it: cclib imports it when present, which changes the runs (see
   the comment in `environment.yml`).

2. **TREXIO 2.6.1 and QMCkl 1.1.0** (C libraries, built from source, as on the cluster):

       ./configure --prefix=$HOME/opt/trexio && make && make install                 # trexio-2.6.1
       ./configure --prefix=$HOME/opt/qmckl --enable-hpc --enable-python && make && make install   # qmckl-1.1.0

   with the HDF5 of the conda environment (1.14.3) and TREXIO found by the configure of QMCkl. Then
   the Python bindings, from `qmckl-1.1.0/python` (needs `swig`, in the environment), installed into the
   conda environment. On the cluster they are linked with an rpath to the environment, QMCkl and
   TREXIO libraries; otherwise `LD_LIBRARY_PATH` must contain `$HOME/opt/qmckl/lib` and
   `$HOME/opt/trexio/lib`. *(To be confirmed by the first installation on a clean machine: the exact
   commands of the bindings were not recorded.)*

3. **From the system**: a TeX Live with `pdflatex` and the packages lmodern, geometry, xcolor, array,
   longtable, xltabular, tabularx, float, placeins, graphicx, lastpage, titlesec, datetime,
   extramarks, fancyhdr (Debian / Ubuntu: `texlive-latex-extra`, `texlive-fonts-recommended`); `Xvfb`
   (`xvfb-run`) to draw the pictures without a display.

4. **QuChemReport**, from the repository:

       pip install --no-deps -e .                 # the command quchemreport (pyproject.toml)
       xvfb-run -a quchemreport -c example.yaml   # from the root of the repository: formaldehyde, 7 pages

   Even `quchemreport --help` needs a display (Mayavi is imported at start): run it under `xvfb-run`.

5. **Check** the installation: `QUCHEMREPORT_PYTHON=$(which python) tests/run_tests.sh` (fast tests;
   the script defaults to the Python of the cluster), then the snapshot tests, which compare 11 full
   reports with those of the laboratory (values exactly, pictures to the pixel):

       QUCHEMREPORT_PYTHON=$(which python) \
       QUCHEMREPORT_SNAPSHOT_IGNORE_ENV=libqmckl_sha256,libtrexio_sha256 tests/run_tests.sh all

   A snapshot records its environment (`tests/snapshots/<case>/env.json`) and is skipped when it
   differs; QMCkl and TREXIO built on another machine always differ in their hash, hence the variable,
   which lets the comparison run anyway. A failure then starts with the number of values that differ
   and the largest relative difference; any other difference of `env.json` still skips the test.
