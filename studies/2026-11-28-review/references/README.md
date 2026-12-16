# Step 0 of the review: references, tolerances and coverage (28/11/2026)

Code: quchemreport **37f417d**, cclib of /applis (see `runs/*/*/env.txt`), shared env
/applis/conda_envs/quchemreport. Approved by the maintainer on 28/11/2026 (parts A and B).
Nothing of the package was modified: the tools below wrap it from outside.

## Tools (`tools/`)

| Tool | What it does |
|---|---|
| `snapshot_run.py REPO CONFIG RUN_DIR` | Runs a report as `cli.py` does; saves the LogData of every step (`logdata.json.gz`), ComputedData after `compute_data` (`computed_compute.json.gz`) and before `generate_report` (`computed_final.json.gz`), the POV-Ray scene files (`pov_scenes/`), `run_info.json` (host, wall time, peak memory). Floats in full (repr); arrays of more than 20000 values as shape, sum, sum of \|x\|, min, max, sha256. |
| `compare_runs.py RUN_A RUN_B [--rtol R]` | Internal values number by number (count, largest relative difference and where), PNG pixel by pixel (exact: pixels with any channel different, largest channel difference), text files (.tex, .txt, .pov, ...) line by line; PDF skipped (date and time of the run; the .tex is compared). |
| `pov_tolerance.py OUT RUN...` | POV-Ray pictures: all pairs of runs, per picture. |
| `env_record.sh REPO` | Commits, versions, numpy build, `conda list --explicit --md5`, CPU, threads. |
| `coverage_matrix.py`, `line_owners.py`, `uncovered_by_function.py` | Which case executes which function / line; lines never executed grouped by function. |

Jobs: `jobs/run_case.slurm CASE RUN [cov]` (8 CPU, `OMP/OPENBLAS/MKL_NUM_THREADS=8`,
`resources.nproc: 8`), `jobs/cov_tests.slurm`. Cases: `cases/*.yaml`.

| Case | Content | Wall time gn02 / gn03 (s) | Peak memory |
|---|---|---|---|
| azulene | g09; OPT, FREQ, TD, TD_T, SP±; selection `all_states` | 731 / 651 | 10.2 GB |
| acetone_g09 | g09; + OPT_ES1, OPT_ET1; selection `relevant` | 332 / 254 | 8.5 GB |
| acetone_orca | ORCA 6.1 CPCM; TD_SOC, OPT_ET1_SOC; selection `dominant_only` | 338 / 262 | 8.8 GB |
| acetone_g09_pov | acetone_g09 with `renderer: povray` | 702, 640 / 634, 586 | 8.5 GB |

## A. Reproducibility and tolerances

- **VTK path: bit-identical.** For the three VTK cases, run1 (gn02) and run2 (gn03) give the same
  LogData, ComputedData (809779 + 133606 numbers for azulene, 0 different), the same 165 / 60 /
  48 pictures to the pixel and the same text files. Also identical: the coverage runs (azulene
  on cn04, a Xeon Silver 4114, another CPU model). So, with 8 threads, the results do not depend
  on the node among gn02, gn03, cn04: **rtol = 0** for the internal values and exact pictures.
- **POV-Ray path:** the internal values and the 58 scene files (`.pov`) are identical from run to
  run and node to node (run3 gn02 / run4 gn03). The pictures are not: over the 15 pairs of 6
  runs (gn02 and gn03, with and without coverage), 57 of 60 pictures differ (not the MEP colour
  bar and the two spectra), at most **5.06 % of the pixels**, largest channel difference
  **96/255**, mean channel difference at most **0.031/255**. Same size on one node (gn02 vs gn02:
  4.86 %), so it is the random soft light (area light `jitter`) and radiosity, not the node.
  Proposed check for a refactoring of the POV-Ray path: the `.pov` scenes strictly identical
  (they are what the code produces); the pictures within the measured values above, as a
  second check only (`compare/pov_tolerance.json` gives them picture by picture).

## B. Coverage (coverage 7.17.5, `COVERAGE_CORE=sysmon`: lines, not branches)

All runs together (4 cases + 234 fast tests + 10 slow tests): **88.7 % of 7091 lines; 803
never executed** (`coverage/uncovered_first_pass.md`, by function). Fast tests alone: 57 %. The
two passes (without, then with contexts) give the same 803 lines. Per case and per slow test:
`coverage/matrix.json` (function -> cases), `tools/line_owners.py` (line -> cases). The table
of cases x features is in `tests/README.md`.

Note: in the first pass, the per-process data files disappeared after `coverage combine
--keep` (cause not found); only the combined file was kept (`coverage/combined_first_pass/`).
The second pass keeps the raw files (`coverage/ctx_raw_backup/`).

### Never executed by anything

- **Dead code (16 functions):** orbkit path (`json2orbkit.convert_data`, orbkit branches of
  `calc_orb.MO` / `nto_pair`, `_init_ORB_grid`), the MEP child process
  (`USE_MULTIPROCESSING = False`: `compute_MEP_worker` and 35 lines of `compute_MEP_maps`),
  `plotUVvis.GaussianSpectrum`, `parser_engine/sparse.py`, `turbo_colormap.interpolate*`,
  `scanlog.split_logfile_gamess`, `unsupported_solver`, `_try_key_insertion`,
  `generate_report.add_row_filter`, `figure_two_col`, `conformity.compare_refs`,
  `units.nm2wnb`, `povray._warn_once`, `config.validate_spectrum_range`.
- **Features never reached by a full report:**
  - open-shell reference: alpha/beta MO diagram, transition table with <S2>, alpha/beta NTO
    (the SP+/SP- ions are open shell, but only their energies and the Fukui functions are used);
  - verbosities `si` and `text` (every report run is `full`);
  - a chiral molecule: the CD and CPL code runs only for acetone ORCA, which is **achiral**
    (finding below);
  - output options at a non-default value: `camera_views` 1 / 2, `spectrum_axis`,
    `spectrum_range`, `colors`, `specular`, `if_exists` stop/new (fast tests only);
  - imaginary frequencies (transition state): `format_imaginary` reached by a unit test only;
  - "additional molecule representation" section (a log with another bond topology);
  - IR text when no vibration is IR-active or above the threshold; MEP with two views;
    MEP caption without any extremum;
  - error and fallback paths: missing MO coefficients, incompatible NTO, MemoryError, wrong
    root number for an optimized excited state, unknown selection mode.

### Finding during the measurement (not fixed)

- **ORCA acetone is taken as chiral.** ORCA prints rotatory strengths up to |R| = 0.396
  (1e-40 cgs, state 9-1A, TD_SOC.out l. 4390-4415) for acetone (C2v, achiral); `is_chiral`
  (compute.py, `CHIRAL_ROTATORY_STRENGTH = 1.0e-3`) then draws CD and CPL spectra
  (`img-log2-UV-CD-Spectrum.png`, `img-log5-UV-CD-Emi-Spectrum.png`). Gaussian prints about
  4e-4 for the same molecule. To be decided by the maintainer ([calibration] of the threshold,
  or a symmetry criterion); added to the journal as 1.14.
- cclib still calls Open Babel inside `writejson` ("Open Babel Warning in InChI code: Accepted
  unusual valence(s)" in every run log): noise only, the values are not used.

## C. New cases: snapshot tests (approved by the maintainer on 28/11/2026, all the proposed cases)

- Test data added to tests/data (3.8 MB in all, budget 10 MB): the O2 and HCFClBr series of
  validation/calculs_20261123 (Gaussian 09 and ORCA 6.1), with inputs and jobs.txt; the logs
  already there (O2 TD, O2 ORCA OPT_ES1) are byte-identical to those of the series.
- Snapshot tests (versioned): `tests/snapshot_run.py` (runner, as this folder's snapshot_run.py,
  arrays above 1000 values stored as summary + sha256), `tests/snapshot.py` (cases, environment
  fingerprint incl. sha256 of the cclib sources and of libqmckl / libtrexio, comparison,
  regeneration with `tests/run_tests.sh --snapshots-regenerate`), `tests/test_snapshots.py`,
  references in `tests/snapshots/` (804 kB). Fixed threads: 4 (`snapshot.THREADS`).
- Cases: o2_g09, o2_orca (open-shell UKS reference), hcfclbr_g09 (chiral; camera_views 2,
  spectra in nm on [120, 300]), hcfclbr_orca (chiral, SOC; spectra in eV, colours, specular
  0.2), h2co_si, h2co_text (verbosities), hcn_ts (imaginary frequency), h2co_pov (POV-Ray: 34
  scenes compared; the one without a picture is img-log1-MEP_overlay, an intermediate picture
  composed into the MEP one).
- References made on gn02 (job 60327, 1074 s); the 8 tests pass on gn03 (job 60328, 601 s), on
  cn04 (Xeon Silver 4114, job 60329, 978 s) and under coverage on gn02 (job 60331): no
  environment skip, no difference.
- Negative check (throwaway worktree, removed): `Eh_to_eV` 27.21138505 -> 27.21138506 makes
  h2co_text fail on the 6 CDFT values (A, I, Eta, Khi, Omega, DeltaN; relative change ~4e-10)
  while the .tex is unchanged (rounded): the snapshot sees what the report hides. hcn_ts passes
  with that change, rightly (no SP+/SP-, no CDFT).
- Coverage with the snapshot tests: 739 lines never executed (was 803), 15 dead functions.
  Measured line by line (coverage/ctx_all, tools/range_owners.py): alpha/beta MO diagram and <S2>
  (o2_g09, o2_orca), "no IR-active vibration" (O2), MEP two views (hcfclbr_g09), si/text
  branches (h2co_si, h2co_text), CD of a chiral molecule (hcfclbr_g09/orca), Jablonski + SOC
  couplings (hcfclbr_orca), imaginary frequency (hcn_ts), spectrum_range (hcfclbr_g09), POV-Ray
  export (h2co_pov). Still reached by nothing: MEP caption without extremum, "no vibration above
  the threshold", the additional-topology section, the selection cap; CPL and phosphorescence
  pictures only by acetone ORCA.
