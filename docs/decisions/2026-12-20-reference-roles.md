# The reference, chosen per role

- Date: 2026-12-20
- Status: accepted (Thomas Cauchy, 20/12/2026: D1, D2, D4, D5 as proposed; D3 = 1e-6 hartree)
- Kind: science, with one calibration (D3) (see CONTRIBUTING.md)
- Code: `data_enrichment.reference_roles`; `quality_check_engine.conformity.check_reference_type` (first, narrow
  step, e0e1680)
- Study: `studies/2026-12-20-reference-tolerance` (D3)

## Problem

One YAML flag, `reference: true`, served most uses of "the reference" (the zero-point energy of the ground
state and the orbitals of the grids could already come from another log), and only the number of flagged logs
was checked. The Codex audit of 20/12/2026 (finding A1) reproduced, with the Gaussian acetone logs of
`tests/data` and the default checks: the cation single point as reference gave S1 an adiabatic energy of
-5.471 eV and a 0-0 wavelength of -224 nm (3.964 eV and 317 nm with the optimization); the S1 optimization as
reference gave an adiabatic energy equal to its own vertical emission (3.1216 eV). Finding B1: the
ground-state zero-point energy of the 0-0 energy was the first one in the YAML order (acetone OPT,
FREQ_scaled097, FREQ, OPT_ES1, FREQ_ES1: no 0-0 energy; FREQ before FREQ_scaled097: 3.905 eV).

Thomas Cauchy asked (20/12/2026) whether quchemreport should find a good reference itself, for what is asked.
The uses (`metadata.ref_log_file_idx`, 38 uses in 16 files) need different things:

| Role | Code | Needs |
|---|---|---|
| E. Energy zero of the optimized excited states (adiabatic, 0-0, state-specific absorption and adiabatic) | `data_enrichment/relaxed_states.py` | a ground-state minimum: converged optimization, SCF energy, same medium and method as the excited state |
| Z. Zero-point energy of the ground state | `relaxed_states._ground_state_zpe` | a frequency job at that minimum, no imaginary mode, same medium, same scale factor as the excited state's |
| M. Spin of the ground state (spin-allowed emission, fluorescence rate) | `relaxed_states._relaxed_state` | the multiplicity of the minimum |
| N. N-electron system of the ions (I, A, CDFT indices, Fukui) | `data_enrichment/reactivity.py` | the ground state at the geometry and in the medium of the ions |
| P. Orbitals of the grids | `conformity.select_reference_data` | MO coefficients and basis set at the geometry, orientation, charge, multiplicity and medium of the reference |
| G. Identity and geometry shown | `compute.extract_simple_data`, `data_enrichment/molecule.py` | the optimized ground-state geometry and charge |

A transition state (snapshot `hcn_ts`) is a valid geometry, picture source and N-electron system, not a
minimum for a 0-0 energy; a gas-phase optimization is the zero of the gas-phase excited states, not of those
in water.

## Options

- (a) Keep the flag as the only reference and check it narrowly (type opt or freq, no excited-state type).
  Done first (e0e1680), because it removes the -224 nm at once.
- (b) Choose the log of each role among the ground-state candidates. Chosen, on top of (a).

## Decision

1. **Candidates** (D1). A ground-state candidate is a parsed step whose YAML types contain `opt` or `freq` and
   no excited-state type, with the charge and multiplicity of the ground-state optimizations. Each role keeps
   the candidates that meet its conditions (table above): E and M an optimization not flagged as unconverged,
   an SCF total energy, the medium and method of the excited state, no imaginary mode when frequencies are
   known at that geometry; Z a frequency job with a zero-point energy, no imaginary mode, the medium, the scale
   factor of the excited state's zero-point energy; N the geometry, orientation and medium of the ions; P as
   today; G any candidate. A transition state is accepted for N, P and G, refused for E, Z and M.
2. **Several candidates** (D2), never decided by the order of the YAML file. Candidates whose value (energy,
   zero-point energy) agrees within the tolerance are equivalent; the one used is chosen by a fixed priority
   (the flagged log, then `[opt, freq]` in one file, then `opt`, then `freq`, then the order of the steps
   within one log) and named. "In one file" is a property of the YAML entry: since the types are given step by
   step (20/12/2026), the optimization step of a Gaussian `opt freq` file is typed `opt` alone and keeps that
   rank (Codex review of ce581b5, finding F1). Candidates that disagree: the value is not given, with the spread and the
   files, unless one is flagged; then the flagged one is used and a note gives the spread.
3. **Tolerance** (D3, calibration): **1e-6 hartree** (0.027 meV), for ground-state SCF energies and zero-point
   energies. Study (149 pairs of ground-state logs at the same point in `tests/data`): the same kind of job
   agrees to 0 or below 1e-8 hartree (Gaussian 09 OPT, FREQ, TD, SP; ORCA single points among themselves);
   an ORCA optimization against single-point jobs differs by 5.1e-6 to 7.3e-5 hartree (0.14 to 1.98 meV) in
   every ORCA folder, almost entirely from the final COSX exchange integration (at most 1.3e-7 hartree is left
   once the two printed corrections are subtracted): at one geometry and grid this correction moves by
   up to 7.7e-5 hartree with the SCF settings, without following their tightness (numerical noise; job 65129 of
   the study). 1e-6 sits two decades above the first group and five times below the second; any value from 1e-7 to 5e-6
   would split the SCF pairs the same way. For zero-point energies, the one pair of different jobs with the same
   scale factor (ORCA 7 acetone OPT_FREQ and FREQ, 4.06e-6 hartree, 0.11 meV) is refused at 1e-6 and would be
   accepted from 4.1e-6 (corrected after the Codex review of 20/12/2026: this text claimed the whole interval for
   both kinds of value).
4. **The flag is optional** (D4). Absent: the candidates decide, and the report stops only when role G or P
   has non-equivalent candidates. Present: it must pass `check_reference_type` (else stop), it wins ties and
   disagreements, and in a role where it is not eligible the report says which log was used instead or why the
   value is refused. Existing YAML files keep their meaning.
5. **Several media** (D5, with `checks.solvent: false`): E, Z, M and N are chosen per medium; the excited
   states in water get the zero of the ground state in water instead of no value.
6. **Traceability**: the log-file table of the PDF and the JSON say which log served which role.

Commits, one kind each, in the order of the implementation: e0e1680 (science, the narrow check), 387732c
(refactor, its documentation), f58ccf7 (refactor, roles asked to `reference_roles`), 2459cc4 (calibration, D2 and D3), f32c8a0 (science, Z by the rule), 1e843e4
(science, N), bb0a525 (presentation, roles in the PDF and JSON), f3956eb (science, the flag optional), then the
documentation (e1a0408, refactor) and the snapshot regeneration (0516a5d, refactor); then the logs of gas-phase
butadiene computed for D5 (refactor, `tests/data/gaussian/butadiene_gas`) and E per medium with its eligibility
(science, D1, D2, D5). M is not chosen apart: every candidate has the multiplicity of the reference (D1).

## Addenda (20/12/2026, during the implementation)

- **Role N** (Thomas Cauchy, option (b)). The N-electron system of each ion is a log of the neutral molecule in the
  medium and at the geometry of that ion, with the same kind of total energy, chosen by D2: a ground-state
  candidate or a **single point of the neutral molecule** (the usual way to compute ions in a solvent, Gaussian
  h2co `SP_SMD`). Formaldehyde with a gas-phase reference and the ions in water: I = 7.180 eV (Gaussian 09 SMD)
  and 7.506 eV (ORCA 6.1 CPCM) against the neutral molecule in water, the values of a reference in water, instead
  of 7.129 and 7.352 eV, which mixed two media (the difference is the solvation energy of the neutral molecule). With no such log,
  the reference, with the warning given until now. The 3D Fukui functions of an ion whose neutral molecule is not
  the reference and is in another medium than the orbitals of the grids (role P) are not drawn, with a warning: the
  orbitals of role P are not chosen per medium.
- **D4** is a science change (f3956eb): without the flag, quchemreport marks one log of type opt or freq without an
  excited-state type (`[opt, freq]` first, then `opt`, then `freq`, then the order of the file), says so in a note,
  and stops when the ground-state logs of that charge and multiplicity are not at one geometry (nuclear repulsion
  energy) and in one medium. A log marked this way is not a choice of the user: it does not settle a disagreement
  of D2.
- **Traceability** (Thomas Cauchy, option (a)). The JSON export names the log of roles E, Z and N
  (`ground_state_file` and `ground_state_zero_point_energy_file` of each optimized state, `neutral_file` of the
  reactivity); the PDF adds one sentence under the table of the log files only when one of them is not the
  reference. Not covered: the ground state of a state-specific absorption computed without its relaxed
  counterpart (`ground_state_file` is filled only with an adiabatic value), and role P, named in a note only.

## Implementation status and open points (20/12/2026, after the Codex reviews)

Two Codex reviews of the commits above (`validation/codex_review/284d68d..f3956eb/REVIEW.md` and the review of the
documentation commit) checked that every science commit has tests that fail before it and pass after it, and found
where the implementation differs from the decision above. Each open point is to be decided on its own.

- Done: the narrow check (a); Z and N chosen by D2 and D3; the flag optional (D4); traceability as above; E
  chosen per medium (D5) among the converged ground-state optimizations (type opt and cclib optdone true) with the
  charge and multiplicity, in the medium and at the level of theory of the excited state (functional or method, and
  basis set: number of functions, else name), with an SCF energy, by D2 and D3, then refused when the one chosen, or
  a log of that medium at its geometry, has an imaginary frequency (D1). A frequency job, or the frequency step of
  an ORCA multi-step file, is not a candidate of E (D1): ORCA 7 acetone OPT_FREQ and FREQ no longer compete. An optimization that did not converge is left out, and refuses the value only when no other remains
  (Thomas Cauchy, 20/12/2026, Codex review of aad557c, finding F1).
- M is the multiplicity of the reference, which every candidate shares by definition (D1): not chosen apart. A
  reference of type `freq` alone is accepted: E then refuses the adiabatic and 0-0 energies ("no optimization of
  the ground state"), while the vertical absorption, the Stokes shift and the rates, which do not use E, are
  still given.
- D2 as implemented: equivalent candidates of the same kind in different files are ranked by the order of the
  YAML file (the model index), not only by the order of the steps within one log.
- D4 as implemented: the stop compares the nuclear repulsion energy (relative tolerance) and the medium of the
  ground-state logs with the charge and multiplicity of the chosen entry, not the superposition, the mirror image,
  nor the logs of another multiplicity; it stays active when `checks.solvent` or `checks.nuclear_repulsion` is
  off (with those checks off, two ground-state optimizations in two media stop the report until one is marked).
- Z of the excited state as implemented: the first zero-point energy found among the logs of that state, whatever
  their YAML types; a missing one is skipped, and a wrong scale factor or an imaginary mode on that log refuses the
  0-0 energy even when a later log would give it.
- Open points from the review of 71405f4 (Codex, 20/12/2026, validation/codex_review/ef727b5..24340b3): the
  frequency step of a Gaussian Link1 file, which prints "Optimization completed" (cclib optdone true), was a
  candidate of E (settled on 20/12/2026: each step gets its own type, checked against what it is, scanlog.step_types);
  the state-specific rows (cLR, external iteration)
  ask E with the level of the first log of their group, not of the log of their energy, which can depend on the
  order of the YAML file when the levels differ (`checks.theory: false`); the notes of the table (regimes of the
  solvent, scale factors) and the warning of two geometries name the rows by their state only; the user
  documentation promises checks that `checks.nuclear_repulsion: false` switches off (geometry of a `td_es` log).
- Open points found by the reviews (code, one decision each): a reference whose list of types also contained `sp`
  escaped the charge and multiplicity checks (a cation single point typed `[sp, freq]` became the reference: acetone
  S1 got an adiabatic energy of -5.471 eV); settled on 20/12/2026 by the types given step by step and checked against
  each step (scanlog.step_types: such a declaration stops), except that in a multi-step entry the reference
  model was its first step with orbitals, which could be an ion single point (Codex review of ce581b5, finding
  B1; settled on 21/12/2026: the reference model is the step typed `opt` or `freq`, and its orbitals come from
  a log of the same state, conformity.select_reference_data), and that a word of an ORCA comment on the input
  line is read as an optimization keyword (finding B2, a [science] point of its own); the fallback of N to the reference is not checked for geometry or kind of
  energy (with `checks.nuclear_repulsion: false`, acetone SPplus_startgeom gives I = 9.4358 eV against OPT) and
  gives no warning in the same medium; the cation and the anion can be matched with neutral molecules in two
  media, and the global indices then combine them; Z is not tied to the geometry of the energy zero when
  `checks.nuclear_repulsion` is off; Z of the excited state as above; two candidate neutrals that disagree and
  are both single points ask the user to mark one, which marking cannot settle (only a log of type `opt` or
  `freq` can be marked), and the warning "no neutral in the medium" is also given when one failed another
  condition; the spin-contamination marks of the CDFT section are given for the reference even when it did not
  serve as neutral, and repeated for a neutral shared by both ions; two logs with the same name in two folders
  are shown with the same name (parent folder and file), so the PDF sentence and the JSON cannot tell them apart;
  the docstrings of `reference_roles` and of the N functions of `reactivity` lack their Returns sections. From the
  review of role E (Codex, 20/12/2026, validation/codex_review/0516a5d..aad557c): two optimized excited states in
  two media with the same nuclear repulsion energy are grouped as one state (relaxed_states._same_point does not
  compare the medium; audit A3); the solvation regime of the SCF of the zero (equilibrium) is not checked, nor the
  convergence and the imaginary modes of the excited-state optimization (audit A6, excited side); the text of D1
  and the status above differ on M (eligibility of M to be decided). The PDF table of the relaxed states failed with a
  gas-phase row beside a solvated one and named the solvation scheme only: it names the medium of each row since
  20/12/2026 (finding B1).

Checks recorded in `REPRISE.md` (20/12/2026): fast tests in a frozen checkout of e0e1680 (866 passed), f32c8a0
(869) and f3956eb (883); slow tests of e0e1680 (Slurm job 65087) and f32c8a0 (65231), 28 passed each; for the
other commits the journal records no full run in a frozen checkout (their fast tests are included in the runs of the
later commits, which contain their code). The snapshot regeneration (job 65422, run on f3956eb) adds only the four
role keys and `metadata.reference_automatic` to the saved values (no value changed, every report.tex identical);
the exported JSON carries them under its own names (`ground_state_file`, `ground_state_zero_point_energy_file`,
`neutral_file`; the automatic flag is not exported). Fast tests of the documentation commit: 883 passed; slow tests
of the regeneration commit (job 65559), which compare the 12 reference reports: 28 passed. The snapshots do not
cover the automatic reference nor a role sentence (every case marks its neutral reference), nor which neutral
served which ion (both are the same log in every case): to be added with the tests of the open points.

## When to reconsider

- A program whose equivalent jobs differ by more than 1e-6 hartree at the same settings (an SCF converged
  more loosely than 1e-6 by default): measure it before widening the tolerance.
- Reports that combine several conformers or several levels of theory on purpose.

## References

- Codex audit of 20/12/2026: `validation/audit_codex_20261219/AUDIT.md` (A1, B1), reproduced by Claude on
  284d68d (`REPRISE.md`, 20/12/2026).
