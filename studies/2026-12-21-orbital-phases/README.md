# Signs of the orbitals of a TD log without its own orbitals (study, 21-22/12/2026)

Question. A TD log without MO coefficients (Gaussian without `pop=full gfprint`, ORCA without `Print[ P_MOs ]`) used the
orbitals of the pictures (`conformity.select_reference_data`: the reference, or another log of the same state) for its
density differences, transition densities, NTO, d_CT and q_CT. Its amplitudes refer to the orbitals of its own SCF, signs
included, and the sign of an orbital is arbitrary. When are the lent orbitals those of the amplitudes? Thomas Cauchy
asked for this point on 21/12/2026, after a first measurement on the ORCA logs of `tests/data`.

## Logs

All in `tests/data` (inputs and jobs beside them):

- Gaussian 09 D.01: acetone `OPT`, `TD` (`geom=check guess=read`), `TD_noread` and `TD_noread_noMO` (the TD
  without `guess=read`, with and without `pop=full gfprint`; Slurm jobs 66000 and 66007, 21/12/2026); formaldehyde
  `OPT`, `TD` and `TD_noMO` (`guess=read`), `TD_full` (no `guess=read`); camphor `OPT`, `TD`.
- ORCA 7.0.0: acetone `OPT_FREQ`, `TD`, `TD_noMO` (TD without `Print[ P_MOs ]`, job 66010); ORCA 6.1: formaldehyde,
  camphor, HCFClBr `OPT_FREQ` and `TD`.

## Measurements

`sign_errors.py` (output `sign_errors.txt`) compares the orbitals of a TD with its own orbitals with those of the log that
would lend them, and puts the amplitudes of the TD on the lent orbitals: error of the transition density T = X + Y (the
smaller of the two global signs) and of the density difference (blocks X X^T + Y Y^T and X^T X + Y^T Y), relative
Frobenius norms in the MO basis. Every pair has the same orbitals up to sign (|cos| >= 0.999), except 2 of 234 for
camphor with ORCA (see the [calibration] part below).

| TD log on the orbitals of | Same SCF energy | Orbitals of opposite sign | Transition density error | Density difference error |
|---|---|---:|---|---|
| Gaussian acetone `TD` (guess=read) on `OPT` | yes (0) | 0 of 72 | 0 | 0 |
| Gaussian acetone `TD_noread` (own guess) on `OPT` | yes (0) | 3 of 72 (MO 3, 22, 39) | 0.011-0.098 (S1-S9), 0.302 (S10) | <= 0.014 |
| Gaussian h2co `TD`, `TD_full` (own guess) on `OPT` | yes (0) | 0 of 34 | 0 | 0 |
| Gaussian camphor `TD` (guess=read) on `OPT` | yes (0) | 0 of 197 | 0 | 0 |
| ORCA 7 acetone `TD` on `OPT_FREQ` | 5.1e-5 hartree | 44 of 86 | 0.09-1.24 | 0.03-0.38 |
| ORCA 6.1 h2co, camphor, HCFClBr `TD` on `OPT_FREQ` | below 1e-4 | 17 of 38, 129 of 234, 29 of 83 | see `sign_errors.txt` | |

The twins without orbitals (`TD_noread_noMO`, `TD_noMO`, ORCA `TD_noMO`) have exactly the amplitudes of their twin with
orbitals: what they would have got before this point is the line of their twin.

Why Gaussian keeps signs that ORCA does not (`convention.py`, `ties.py`): in every Gaussian log read the largest
coefficient of each orbital is positive (h2co, camphor, HCFClBr: all orbitals; acetone: all but MO 37, a tie), in ORCA
about half (0.51). An observation on these logs, not a documented rule of Gaussian (to be confirmed). When two
coefficients have the same size and opposite signs (symmetry), the noise of the SCF decides: 2 such orbitals in h2co,
15 in acetone, 17 of 30 per spin in O2, 0 in camphor and HCFClBr. In the comparisons of the table above, the SCF that read orbitals
(`guess=read`: acetone and camphor `TD`) kept their signs (0 changes); one that starts from its own guess may not (acetone
`TD_noread`, 3 changes, 2 of them tied). This is what was measured, not a property of `guess=read`: Gaussian `o2/TD.log`,
with `guess=read`, swaps two degenerate orbitals (finding N1 below, 22/12/2026).

TheoDORE 3.2.1 (master 746f855; Omega matrix, fragments C=O / CH3 / CH3, `Om_formula=2`; X only, its convention for a
full TD-DFT; inputs and tables in `theodore/`): the same numbers for acetone `TD` with its own orbitals (a), `TD` on
the orbitals of `OPT` (b) and `TD_noread` with its own orbitals (c); other numbers for `TD_noread_noMO` on the orbitals
of `OPT` (d): S3-S10 CT up to +0.023 (S10 0.830 -> 0.853), RMSeh up to +0.033 Angstrom. TheoDORE accepts (d): its own
check (geometry, SCF energy, orbital energies) does not see signs. Independent of QuChemReport's grids, it confirms that
the signs matter and that the SCF energy does not detect them.

## Rule of 21/12/2026, replaced on 22/12/2026 (next section)

Commit "[science] Densities of a TD log only with the orbitals of its amplitudes", Thomas Cauchy 21/12/2026.

`excited_states._td_orbitals`: the orbitals of the TD itself at the geometry of the reference; otherwise, with Gaussian
only, those of the lending log when (1) the TD is the same state (same geometry, SCF energy within
`SAME_STATE_SCF_TOLERANCE`, 1e-4 hartree); (2) the route of the TD asks `Guess=Read` or `Guess=Checkpoint` and no
other Guess option (`scanlog.scf_guess_from_checkpoint`, removed on 22/12/2026: `TCheck` reads only when the
checkpoint file has orbitals, `Mix`, `Alter`, `Permute` change them); (3) the lending log is the reference, or read its orbitals too. Otherwise no
density difference, transition density, NTO, d_CT or q_CT, with a warning that says what to add to the TD.

The Lambda index (Peach 2008) uses |phi_i| |phi_a| and (X + Y)^2: no sign. It is kept with the lent orbitals when the TD
is the same state, (1). Measured: within 1.6e-6 of the Lambda with the TD's own orbitals (Gaussian acetone, the printed
digits of the coefficients) and 1.0e-4 (ORCA acetone).

Rejected:

- The SCF energy alone: it proves the state (premise of 21/12/2026, superseded: equal SCF energies prove neither the
  same orbitals nor, alone, the same electronic state), not the signs (acetone `TD_noread`: same energy to 1e-9 hartree, 3
  orbitals of the opposite sign; ORCA: 44 of 86).
- `guess=read` alone (first version of the commit): it does not prove the same state (an external iteration reads the
  ground state and ends 8.9e-4 to 1.75e-3 hartree above it), nor that the lending log has the signs read. Codex review
  of the commit (findings B1, B2), checked by Claude: with a reference without orbitals (`OPT_noMO`), the checks lend the
  orbitals of `TD_noread` (its own guess) to the pictures, and a TD with `guess=read` without orbitals got them:
  transition density of S10 off by 0.85 on the grid. Hence condition (3).
- Lambda whatever the state (first version): the orbitals of another state have other shapes; the external iteration
  of h2co in water (1.75e-3 hartree above) gave a Lambda off by up to 1.0e-3 on the orbitals of the ground state.
- Comparing the signs: impossible without the orbitals of the TD, which is the case at hand.

Limits:

- Where the checkpoint file the TD read came from is not in the log (Gaussian prints its name, `o2/TD.log` line 227:
  "Initial guess from the checkpoint file: "TD.chk"", not the calculation that wrote it): a TD that read the checkpoint
  of an unrelated calculation of the same state, started from its own guess, is not detected.
- A `Guess=Read` set in the `Default.Route` file of a site is not in the log: such a TD is refused (the message says to
  write it in the route).
- The convention of Gaussian is an observation on Gaussian 09 D.01 logs; Gaussian 16 was not checked.

## Rule of 22/12/2026 (option A), replaced the same day by the strict rule (below)

The second Codex review of the phase point (5ac4272..e7f01e4, `validation/codex_review/5ac4272..e7f01e4`, checked by
Claude: its probe rerun with the same output, the logs read) found two counterexamples to conditions (2) and (3):

- **N1, on real logs: `guess=read` does not keep the order of degenerate orbitals.** Gaussian `o2/TD.log`
  (`geom=check guess=read`, "Initial guess from the checkpoint file") ends at the SCF energy of `o2/OPT.log`,
  -150.168410015 hartree, after 1 cycle, at the same geometry; its pi_g orbitals 8 and 9 (alpha, -0.31881 hartree; beta,
  -0.09306) are swapped: 2PX of the first O is in MO 9 of `OPT.log` (lines 2092-2102 of the log) and in MO 8 of `TD.log`
  (lines 803-813). With its orbitals removed, the TD got those of `OPT.log` under the rule of 21/12/2026: Lambda off by up
  to 0.32, transition densities by 1.3 to 1.7, density differences by up to 1.37 (relative norms on the grid). The same
  swap is in the [calibration] data below: 18 of the 44 rotated orbitals are in Gaussian pairs, all at a gap of 0, which
  this README and the [calibration] commit first said were all ORCA (`rotations.txt` printed only 15 of the 44 rows).
- **B1, kept from the first review: where the checkpoint file the TD read came from is not in the log.**
  Gaussian prints the name of the file ("TD.chk"), not the calculation that wrote it; a checkpoint copied from an
  unrelated SCF of the same state gives other signs (acetone S10: transition density off by 0.85), and the report
  cannot tell.

Thomas Cauchy chose on 22/12/2026 option A: the density differences, transition densities, NTO, d_CT and q_CT of a TD
from its own orbitals only, at the geometry of the reference; otherwise none, with a warning that says what to print.
Rejected, option B: keep the borrowing with `guess=read`, refuse the states that involve degenerate orbitals and mark the
others "approximate: orbitals assumed identical"; it keeps the pictures of a TD without orbitals, but leaves B1
undetected. Lambda is kept from the orbitals of a log of the same state (geometry and SCF energy), except for the states
that involve degenerate orbitals of that log ([calibration] below), whatever the program. A TD with its own orbitals
uses them even when no log lends orbitals to the ground-state pictures (finding N3: it was refused then).

## [calibration] Degenerate orbitals: no Lambda from another log (22/12/2026), withdrawn with the strict rule

The threshold and the energy check below are no longer in the code; the measurements stay, as the reason why a Lambda
borrowed from another log needs guards that the strict rule makes unnecessary. The code that used them is on the branch
`archive/phase-borrowing-20261222` (commits 7af1f10, de16133 there).

Lambda does not depend on the signs, but on |phi|: two degenerate orbitals may be combined otherwise by each SCF, and
then their moduli differ. Thomas Cauchy chose on 22/12/2026 (option A of the Codex review) to leave out the Lambda of a
state whose pairs include such an orbital, with a threshold measured on the logs.

`rotations.py` (output `rotations.txt`): the 90 pairs of logs of the same state (`../2026-12-21-same-state-scf/pairs.txt`,
|dE| <= 1e-4 hartree) that both have orbitals; for each orbital, whether it rotates between the two SCFs (|cos| < 0.999,
sign aside) and its gap to the nearest orbital in energy. 44 of 4009 rotate: 26 in ORCA pairs (orca6 O2 OPT_FREQ / TD: the
degenerate pi and 1s pairs, gap 0; orca6 camphor: MO 9 and 10, two 1s, gap 3.0e-5 hartree) and 18 in Gaussian pairs,
all at a gap of 0 (O2 `OPT` / `FREQ` and `OPT` / `TD`, both with `guess=read`: alpha 8, 9, 26, 27 and beta 8, 9;
the two steps of planar NH3: MO 3-4, 16-17, 19-20). Corrected on 22/12/2026 (Codex review of 5ac4272..e7f01e4, finding
N1): this paragraph first said "all in ORCA pairs, none in the Gaussian pairs, even at a gap of 0", read from
`rotations.txt` when it printed only the first 15 rows; it prints them all now, with the count per program.
The gaps of distinct orbitals start at the printed precision (1e-5 hartree) with no break in their distribution (`gaps.py`: 211 gaps below 1.5e-5, 101 from 1.5e-5 to 1e-4, 164 from 1e-4 to 1e-3 over every log with orbitals).

`lambda_rotations.py` (output `lambda_rotations.txt`, run before the guard): Lambda of the ORCA TD logs on the orbitals of
their optimization against their own: O2 off by up to 0.032 (the pi orbitals); camphor 4.3e-5 (its rotated 1s orbitals
are in no pair that counts), acetone, h2co, HCFClBr at most 1.0e-4 (two SCFs).

Decision: `DEGENERATE_ORBITAL_GAP = 1e-4` hartree (`utility_services/parameters.py`), a round value 3.3 times the largest
gap of a rotated orbital. It leaves out the Lambda of every state of O2 with ORCA and with Gaussian (each involves a pi
orbital; Gaussian measured on 22/12/2026), and none of acetone, camphor, h2co or HCFClBr; it also leaves out states that
would have been right (198 orbitals of gap <= 1e-4 kept their shape), never one whose orbitals rotated. The 4009
orbitals are those with an energy in `MO_energies` (cut at 10 eV or HOMO + 30); with every energy (Codex, third review,
the same script on `MO_energies_all`): 44 rotated of 5265, the same largest gap, 3.0e-5 hartree.

Energies needed by the check (22/12/2026, Codex review of 5ac4272..e7f01e4, finding N2): an orbital without energy
counted as not degenerate, and scanlog keeps `MO_energies` up to 10 eV or HOMO + 30 (46 orbitals of acetone) while the
amplitudes reach MO 72 (Gaussian) and 86 (ORCA). Thomas Cauchy chose option (b): every energy in a separate field,
`MO_energies_all`, for this check only (`MO_energies`, its tables and its JSON export unchanged); an orbital whose energy
or whose upper neighbour's energy is still unknown (-inf, or a model without the field) refuses the Lambda of its
states. Rejected, (a): the refusal alone, which removed the Lambda of all 10 states of acetone with both programs. With
every energy, acetone keeps its 10 Lambda (smallest gap above MO 45: 7.3e-4 hartree with Gaussian, 2.2e-4 with ORCA 7).

The third Codex review (0153917..11df907 of the archive branch, `validation/codex_review/0153917..11df907`, its probes
rerun by Claude with the same numbers) found the energy check still incomplete: an orbital next to an unknown energy
counted as checked (two energies of O2 hidden: Lambda 0.933 accepted against 0.612 with the TD's own orbitals), and the
Lambda was computed on the grid before the check (a restricted log without energies stopped the report).

## Rule of 22/12/2026 evening: the strict rule

Each rule that kept a part of the borrowing was found wrong in a new case: the signs (ORCA, Gaussian without
`guess=read`), the checkpoint file (B1), the order of degenerate orbitals (N1), the energies needed to see them (N2,
twice). Each answer added a guard, a threshold, a field or a note, for logs printed without one keyword. Thomas Cauchy
chose on 22/12/2026 the strict rule: the density differences, transition densities, NTO, Lambda, d_CT and q_CT of a TD
from the orbitals printed in the TD log itself, at the geometry of the reference; otherwise none of them, with the
keyword to add (`excited_states._td_orbitals`). The energies, strengths, main excitations and spectra of the TD need no
orbitals and stay. The point was rebuilt from 5ac4272 (the borrowing series is kept on the branch
`archive/phase-borrowing-20261222`); a TD with its own orbitals uses them even when no log has the orbitals of the
ground-state pictures (finding N3).

Rejected: Lambda alone from the orbitals of a log of the same state, right within 1.6e-6 (Gaussian acetone) and 1.0e-4
(ORCA acetone) where measured, but only provable case by case, and wrong by up to 0.32 next to degenerate orbitals.

## Before, after

Every TD of the snapshot cases has its own orbitals at the geometry of the reference: no report of the snapshots
changes. A report with a TD without orbitals loses the density differences, transition densities, NTO, Lambda, d_CT and
q_CT of that TD, whatever the program; what needs no orbitals stays when the log has it: its table (energies, f, R;
main excitations from signed amplitudes, not with ORCA without TDA) and spectra (not for the last cycle of an external
iteration).
