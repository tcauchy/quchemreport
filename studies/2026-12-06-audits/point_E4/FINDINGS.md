# E4 survey (07/12/2026, code 915226d, read-only)

Thomas approved E4 on 07/12: (a) review-round test files split by feature; (b) the frozen study
script point_A2/evidence.py is not changed. He asked to extend E4 with three surveys: messages
and verbosity, consistency of the function names, code without tests.

## 1. Messages

Counts (messages.*): debug 21, info 130, note 17, warning 45 (error: raised exceptions, printed by cli.py).
quchemreport.log always receives debug (FileHandler DEBUG); the terminal shows logging.level (info by default).

Dead or wrong:
- 2 leftover `print` on stdout, not in quchemreport.log: conformity.py:147 (optimized excited state
  detected), conceptual_dft.py:70 (OPT/SP charges).
- 6 commented `#print` (wavefunction.py:148, reactivity.py:66, conceptual_dft.py:114-117).
- 17 `verbose` parameters: only conformity.py:586 and :743 still read them (`if verbose: messages.note/info`),
  i.e. a second switch duplicating logging.level.
- `output.verbosity` (full / si / text) is a different thing: the content of the PDF, not the messages.

Noise at info (shown on the terminal at every run):
- Fukui grid diagnostics Rho/d/P0/P1 (conceptual_dft.py:83-86), twice per run;
- "Element of volume : 0.000421875000000003" (transition_densities.py:295), once per TD log;
- "MO Labels and MO Indexes done for X.log" once per log (8 lines for h2co);
- 3 lines of "=====" per section, the first one starting with "\n" (blank line inside the log record);
- empty `messages.info("")` (4) as spacers;
- double "done" lines: "Generating Circular dichroism spectrum done for X ..." then "Circular dichroism
  spectrum done for X." (also absorption, emission), generate_visualization.py:383-405, 573-579.
- "Detected functionals: ['PBE1PBE', 'PBE1PBE', ...]" one entry per log (set would do).

Ambiguous: "Optimized Excited State EDD visualization in progress for the state 1" printed for S1 AND
for T1 (generate_visualization.py:652 prints the index, not the label; compute side prints S1/T1).

Missing at debug (quchemreport.log is the post-mortem record; nothing below is in it today):
- conformity: the compared values (NRE of each log, superposition RMSD and mirror RMSD of A2,
  mirror RMSD of A3 chirality vs CHIRAL_MIRROR_RMSD), the reference log chosen and why;
- grids: origin, step, number of points and memory of each grid (MEP, EDD, Fukui, NTO);
- iso values / cut-offs chosen for every picture (the commented `#print(Cutoffp)` was this);
- state selection: states kept and dropped, and why (state_selection.py has no message);
- spectra: FWHM, range, number of bands drawn;
- MEP extrema: number found / kept by prominence;
- pictures: renderer, file written; report: pdflatex command and return code, .log path;
- durations: no timing of any step (the user on a cluster cannot see what is slow).
Modules with no message at all: state_selection, mep_surface, electrostatic_potential, nto,
chiroptics (one note), geometry, atom_order, TD2UVvis, visu_plots, visu_txt, povray (one warning).

## 2. Function names (488 `def`)

Prefix per layer: compute_ (data_enrichment, 22), fill_ + render_ (report_generator, 11 + 33),
viz_ (9) + output_ (11, generate_visualization only) + write_/save_/textfile_ (visualization).
- conformity `test_*` (8) next to `check_*` (config, conformity): `test_*` looks like pytest.
- 60 names with capitals, three kinds:
  * CamelCase functions that look like classes: CalcCutOff, GaussianSpectrum, Fukui, Fdual,
    Potential, MO, TD, CDFT_Indices, CDFT_plus_Indices, CDFT_minus_Indices;
  * abbreviations mixed with acronyms: absoUV, absoCD, emiUV, emiCD, CDheights, textfile_emiCD,
    compute_es_Abso_and_CD_spectrum, output_es_EDD_OIF_DIP;
  * chemistry acronyms in snake_case names: compute_MEP_maps, render_IR_spectrum, viz_EDD... (readable).
- Same word written several ways: es / excited_states / ES; emi / emission; abso / absorption;
  ref / reference; viz / visu / visualization; MO / orbital.
- Module names: TD2UVvis.py, YAML_loader.py (capitals), visu_mayavi / visu_txt / visu_plots / calc_orb
  (tool or abbreviation instead of theme).
- Duplicate module basenames per layer (excited_states.py in 3 packages...) are intended (step 6).

## 3. Code without tests

Coverage job 61881 (fast + slow, snapshots included; 511 passed in 36 min) on worktree 915226d (removed
after), same method as step 0: **94.5 % of 7630 lines, 423 never run** (step 0, 37f417d: 88.7 % of 7091,
803 never run). Per line: coverage/missing_lines.txt; report.txt, coverage.json.

Functions never run: split_logfile_gamess (GAMESS untested, documented), unsupported_solver,
messages.is_debug (unused), the ground-state dipole option (output_ground_state_dipole, viz_GSDIP,
report topology_and_dipole_figure), the CPL outputs (visu_txt.textfile_emiCD, visu_plots.emiCD).

Paths never run that matter for a user (by priority):
1. CPL spectrum end to end (generate_visualization 565-579, report optimized_excited_states 202-207): no
   test case has an optimized excited state of a chiral molecule (hcfclbr has no OPT_ES).
2. Interrupted job: the last step without normal termination is ignored with a warning
   (scanlog 99 Gaussian, 188 ORCA) — never tested.
3. Excited-state selection dominant_only beyond the first 5 states (oscillator / rotatory thresholds,
   excited_states 135-148); forced states given by number (state_selection 87-88).
4. Sign of the transition density flipped to follow the transition dipole (chiroptics 166-167).
5. Report sections never produced: additional topology (report molecule 321-344), values that
   differ between logs (layout.render_grouped_values_with_logs 381-403), unrestricted MO with only
   alpha or beta picture (report wavefunction 274-277), MEP without extremum (380), CD note of an
   achiral molecule in the CD section (report excited_states 425-428).
6. Conformity stops / warnings: single points only (529), program of the YAML differs from the
   logs (246), no formula read (271), discretization stop (840).
7. Error paths: MemoryError of the EDD (excited_states 316, optimized 207), NTO compatibility
   (excited_states 389-448), nto.py ValueErrors, qmckl_backend ValueErrors, atom_order failures.
Probably dead: compute.normalize_et_energies_format dict branch (79-90, ORCA dict format of
an old cclib?), scanlog theory-array branch (353-373), messages.is_debug.
