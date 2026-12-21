# Same electronic state: SCF energy tolerance of borrowed orbitals (study, 21/12/2026)

Question. A reference without MO coefficients (Gaussian without `pop=full gfprint`, ORCA without `Print[P_MOs]`) takes
the orbitals of another log for its pictures (`conformity.select_reference_data`): same charge, multiplicity, geometry
(orientation included), medium, and, through `check_theory`, level of theory and basis set. Thomas Cauchy asked on
21/12/2026 (with finding B1 of the Codex review of ce581b5) that the two logs also have the same SCF energy, so that the
orbitals drawn are those of the same electronic state. Within which tolerance?

## Data

`pairs.py` reads every step of every log of `tests/data/*/*` (the 207 files of `logs.sha256`, at commit d33989c) as
quchemreport reads them and lists the pairs that `select_reference_data` could join before 21/12/2026: same atoms,
charge, multiplicity, medium, level of theory (`log_data.level_of_theory`), basis set name and Cartesian coordinates
(`geometry.same_geometry`, 1e-4 Å). 228 pairs, sorted by |ΔE| of the last SCF (`total_molecular_energy`) in `pairs.txt`.
One log is not read (`gaussian/h2o/H2O_OPT_ES.log`, a field printed `****`: an excited-state optimization, never a
reference).

| abs(dE) (hartree) | Pairs at the ground-state geometry | What they are |
|---|---:|---|
| 0 to 5.6e-12 | 132 | the same state: Gaussian 09 OPT, FREQ, TD, SP at one geometry (`geom=check`); ORCA single points among themselves |
| 5.1e-6 to 7.3e-5 | 20 | the same state, ORCA 6.1 and 7.0: an optimization against a single point (FREQ, TD) at its geometry, through the final COSX integration with other SCF settings (`studies/2026-12-20-reference-tolerance`, section 2: it moves the energy, not the orbitals) |
| 8.4e-5 | 1 | ORCA 7 MP2 against RI-MP2 (`postscf`): the same Hartree-Fock orbitals, two correlation energies |
| none from 8.5e-5 to 8.9e-4 | 0 | |
| **8.9e-4 to 4.6e-3** | 8 | **another state**: the last SCF of a Gaussian external iteration, the ground state in the reaction field of an excited state (acetaldehyde in ethanol `TD_EI`, 8.9e-4, 5 pairs; h2co in water `OPT_noMO_TD_EI_SP_LINK1` step 2, 1.75e-3, 2 pairs); UHF against ROHF (`postscf/HF_plus`, `ROHF_plus`, 4.6e-3) |

The 67 other pairs are at an excited-state geometry (logs named ES1 or ET1), never a reference: 0 to 5.6e-12 (10),
6.1e-8 to 6.3e-8 (10, a Link1 file that reads the geometry from its input), 2.2e-6 to 4.6e-5 (16, optimizations
against single points), 1.4e-3 to 3.1e-3 (31, the ground state in the solvent frozen by S1: cLR and external
iteration).

## Decision

`SAME_STATE_SCF_TOLERANCE = 1e-4` hartree (`utility_services/parameters.py`). Any value from 8.5e-5 to 8.9e-4 splits
the pairs of `pairs.txt` the same way; Claude proposed 3e-4, near the middle of that interval on a log scale, and
Thomas Cauchy chose 1e-4 on 21/12/2026 ("c'est un chiffre rond"): 1.4 times above the largest difference of the
same state (7.3e-5, ORCA 6.1 h2co OPT_FREQ against TD; 8.4e-5 for the MP2 / RI-MP2 pair) and 9 times below the
smallest difference of another state (8.9e-4, Gaussian 09 acetaldehyde in ethanol, external iteration). The margin
on the side of the same state is the smaller one: an ORCA optimization of a larger system whose COSX noise exceeds
1e-4 would lose the orbitals of its single points (a note names the log and the gap), not get wrong ones.

Not `reference_roles.GROUND_STATE_TOLERANCE` (1e-6, decision D3 of 20/12/2026): that one decides whether two
energies are interchangeable in a value of the report, and refuses the ORCA optimization against a single point;
here the energy only shows that two logs describe one wavefunction, whose orbitals the noise of the final COSX
integration does not change. With 1e-6, an ORCA optimization without orbitals would lose the orbitals of its TD log
(`tests/test_borrowed_orbitals.py`, ORCA 7 acetone).

Limits: one molecule per case, small molecules; the ORCA noise grows with the system (camphor 4.2e-5, h2co 7.3e-5:
no trend over these sizes). Two states closer than 1e-4 hartree (0.063 kcal/mol) with the same charge, multiplicity,
geometry and medium are not separated.

## Reproduce

From the root of a checkout of d33989c or later, in the environment of the tests (command in the docstring of
`pairs.py`); compare with `pairs.txt`. `logs.sha256` gives the checksums of the gzipped logs read.
