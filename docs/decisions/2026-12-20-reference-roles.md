# The reference, chosen per role

- Date: 2026-12-20
- Status: accepted (Thomas Cauchy, 20/12/2026: D1, D2, D4, D5 as proposed; D3 = 1e-6 hartree)
- Kind: science, with one calibration (D3) (see CONTRIBUTING.md)
- Code: `data_enrichment.reference_roles`; `quality_check_engine.conformity.check_reference_type` (first, narrow
  step, e0e1680)
- Study: `studies/2026-12-20-reference-tolerance` (D3)

## Problem

One YAML flag, `reference: true`, served every use of "the reference", and only the number of flagged logs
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
   within one log) and named. Candidates that disagree: the value is not given, with the spread and the
   files, unless one is flagged; then the flagged one is used and a note gives the spread.
3. **Tolerance** (D3, calibration): **1e-6 hartree** (0.027 meV), for ground-state SCF energies and zero-point
   energies. Study (149 pairs of ground-state logs at the same point in `tests/data`): the same kind of job
   agrees to 0 or below 1e-8 hartree (Gaussian 09 OPT, FREQ, TD, SP; ORCA single points among themselves);
   an ORCA optimization against single-point jobs differs by 5.1e-6 to 7.3e-5 hartree (0.14 to 1.98 meV) in
   every ORCA folder, from the final COSX exchange integration under the tighter settings of an optimization.
   1e-6 sits two decades above the first group and five times below the second; any value from 1e-7 to 5e-6
   would split the observed pairs the same way.
4. **The flag is optional** (D4). Absent: the candidates decide, and the report stops only when role G or P
   has non-equivalent candidates. Present: it must pass `check_reference_type` (else stop), it wins ties and
   disagreements, and in a role where it is not eligible the report says which log was used instead or why the
   value is refused. Existing YAML files keep their meaning.
5. **Several media** (D5, with `checks.solvent: false`): E, Z, M and N are chosen per medium; the excited
   states in water get the zero of the ground state in water instead of no value.
6. **Traceability**: the log-file table of the PDF and the JSON say which log served which role.

Commits, one kind each: (1) refactor, roles asked to `reference_roles`; (2) Z by the rule; (3) E and M per
medium and eligibility; (4) N; (5) roles in the PDF and JSON, then the snapshot regeneration; (6) the flag
optional; (7) manual, configuration, example.

## When to reconsider

- A program whose equivalent jobs differ by more than 1e-6 hartree at the same settings (an SCF converged
  more loosely than 1e-6 by default): measure it before widening the tolerance.
- Reports that combine several conformers or several levels of theory on purpose.

## References

- Codex audit of 20/12/2026: `validation/audit_codex_20261219/AUDIT.md` (A1, B1), reproduced by Claude on
  284d68d (`REPRISE.md`, 20/12/2026).
