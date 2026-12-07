# Iso-value study (quchemreport), started 07/12/2026

Purpose: choose the iso-values of the 3D pictures of quchemreport (MO, NTO, EDD, transition
density, Fukui f+/f-, dual descriptor): fixed value by default, share of the quantity enclosed
beyond some size, as discussed with Thomas Cauchy on 07/12/2026 (REPRISE.md of the project,
point "isovalues"). Kept here, outside the project, to be reused.

## Layout

- `code/`: frozen copy of quchemreport at commit d62342e (`git archive`; `code/COMMIT`), with its
  `tests/data` logs. All measurements use this copy, not the working copy of the project.
- `tools/measure_run.py`: runs one report with `code/` and wraps the drawing functions to measure
  every iso-surface picture on the full grid (see its docstring); `tools/make_config.py`: the
  cases; `tools/measure.slurm`: Slurm array, one case per task.
- `existing_logs/<case>/`: `measures.jsonl` (one line per picture), `report.yaml`,
  `console.txt`, the report in `output/`. Cases: logs of the project's tests/data (h2co,
  HCFClBr, O2, camphor g09 + ORCA, acetone ORCA, biphenyl) and azulene
  (logs not distributed).
- `new_calculations/`: push-pull series H2N-(CH=CH)n-NO2 (n = 1, 2, 3, 4, 6, 8, all-trans) and
  ferrocene, Gaussian 09 PBE0/6-31G(d) pop=full gfprint: OPT (opt freq), TD (10 singlets),
  SPplus / SPminus (doublets, Fukui). Start geometries: `tools/make_geometries.py` (RDKit ETKDG +
  MMFF seed 20261207; ferrocene eclipsed D5h from bond lengths); inputs: `tools/make_inputs.py`;
  run: `tools/run_g09.slurm`.

## Definitions (measure_run.py)

Weights: w = psi^2 for the orbitals (MO, NTO), w = |f| for the density-like quantities.
"Share enclosed at c" = sum of w where |f| >= c over the sum of w (both signs together).
"Common iso-value" = one +/-c for both signs; "per-sign" = one c for each sign, from the w of
that sign only (the rule of quchemreport until now, with the sum of the values instead of psi^2
for the orbitals), which enlarges the weaker sign.

## Journal

- 07/12/2026: measure of the existing logs (job array iso-measure); inputs of the new
  calculations written, to be approved by Thomas before running.
- 07/12/2026 evening (Thomas approved running everything): jobs 61980 (h2co, test OK), 61981
  (existing logs 1-7), 61982 (g09 new calculations), 61983 (their measures, after each g09 task,
  in `new_calculations/measures/`). To check and analyse at the next session.
- 07/12/2026: 61980 stopped at the NTO pictures (my wrapper refused the decorator keyword
  `reduction`; fixed in measure_run.py); 61981 cancelled for the same reason, replaced by 62000
  (array 0-7, all existing logs, h2co included). NOTE: the NTO data reach viz_MO already reduced
  (generate_visualization: nto_pair on the reduced grid, then reduction=1), so the NTO pictures are
  measured on the reduced grid (every k-th point, output.image_grid_reduction), the others on the full grid.
- 08/12/2026 (resumed): all jobs checked. g09 (61982): every log Normal termination, no imaginary
  frequency except ferrocene (1 at -26 cm-1, eclipsed D5h kept by symmetry: Cp rotation, barrier
  of a few kJ/mol; Fe-C 2.024 A, C-C 1.424 A; geometry kept for the study). Doublets <S2> 0.77-0.84
  before annihilation (rises with n, push-pull n8 0.84), 0.750-0.756 after. Measures: 62000 (existing
  logs, 0-7) and 61983 (new) all exit 0; 442 pictures. biphenyl_g09: 0 pictures (the test logs have
  no MO coefficients: only the topology picture); acetone_orca: 7. `tools/analyse.py` ->
  `analyse_20261208.txt` (tables per kind, fallback rates).
- Findings 08/12: (1) share enclosed at a fixed c falls with the size of conjugated systems
  (push-pull MO at 0.05: 0.80 n1 -> 0.49 n8; Fukui at 0.0025: 0.66 -> 0.30); (2) diffuse orbitals
  (camphor LUMO+1 6-31G(d)/def2-SVP, azulene NTO S5) hold only 0.02-0.16 at 0.05; (3) o2_g09
  TDEN-T3 is a zero field (max 7e-17, singlet->triplet): the current rule draws noise at 7e-18.
- 08/12/2026: picture boards (Thomas: boards before deciding). `tools/board_run.py` redraws chosen
  pictures under 5 rules (today / fixed A 0.05-0.0025 / A = min(fixed A, 50 %) / fixed B 0.03-0.001 /
  B = min(fixed B, 70 %)), `tools/board.slurm` (array 62011, 7 cases), `tools/make_boards.py` ->
  `boards/<case>.png` + `boards/all_boards.pdf`. Seen: today's per-sign rule misses lobes (ferrocene
  EDD-S1 almost empty, push-pull n1 EDD/TDEN) and inflates the weak sign (azulene EDD-S5
  +0.00067/-0.0087); 0.03 / 0.001 bulky on small molecules (H2CO and ferrocene Fukui become blobs);
  fixed values miss diffuse orbitals (azulene NTO S5 2 %, camphor LUMO+1 9 %), rescued by the %
  floor; 70 % floor bulky on diffuse densities (azulene/camphor TDEN). Recommendation changed to A.
- 08/12/2026: Thomas's rule T (orbitals 0.05 kept within 30-80 % of psi^2, densities 0.0025 within
  15-50 % of |f|, else the bound): rates in analyse.py (density ceiling used on 83-85 % of EDD/TDEN/DD,
  59 % Fukui); boards in `boards_T/` (array 62018, columns today / fixed A / T; BOARD_RULES,
  BOARD_DIR, BOARD_COLUMNS). Seen: orbitals fine (ceiling only small molecules, acetone HOMO 0.0615;
  floors rescue camphor LUMO+1 and azulene NTO S5); density ceiling good on H2CO but hides the donor
  side of the CT EDD/TDEN of push-pull n1 (50 % at 0.021/0.013) and leaves only Fe in ferrocene EDD-S1
  (0.023). Floors at the edge are cosmetic (acetone LUMO+1 0.0495).
- 08/12/2026: Thomas confirmed rule T as is (bounds 30-80 % / 15-50 %) + tolerance 5 % on c.
