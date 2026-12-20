# D3: tolerance of "equivalent" ground-state candidates (study, 20/12/2026)

Question (docs/decisions/2026-12-20-reference-roles.md, decision D3): two ground-state logs eligible for the same role (energy zero,
ZPE) are equivalent when their values agree within a tolerance; otherwise the value is refused unless one is
flagged (D2, approved). Which tolerance?

## 1. Inventory of tests/data (`inventory.py`, `pairs.tsv`)

Every step of every log of `tests/data/{gaussian,orca6,orca7}/*` parsed by quchemreport (cclib 069c4e16);
pairs of one folder with the same charge, multiplicity, medium, functional + dispersion and basis size, and
nuclear repulsion energies within the conformer tolerance (5e-6 relative): 234 pairs. Kept: both logs at the
ground-state geometry (names without ES/ET), both with an SCF total: 149 pairs. One log not parsed
(`gaussian/h2o/H2O_OPT_ES.log`, overflowed field "****", an excited-state optimization: not a candidate).

| |dE SCF| (Eh) | Gaussian 09 | ORCA 6.1 | ORCA 7.0 |
|---|---:|---:|---:|---:|
| 0 (to the printed digit) | 101 | 9 | 5 |
| < 1e-8 | 2 | 0 | 6 |
| 1e-6 to 1e-5 | 0 | 3 | 0 |
| 1e-5 to 1e-4 | 0 | 6 | 11 |
| >= 1e-4 | 6 | 0 | 0 |

- **Same kind of job: identical.** Gaussian OPT, FREQ, TD, SP at one geometry (`geom=check`), ORCA single
  points among themselves (FREQ, TD, TD_SOC, TD_T of one folder): 0 or < 1e-8 Eh.
- **ORCA, optimization against single-point jobs: 5.1e-6 to 7.3e-5 Eh (0.14 to 1.98 meV), every folder.**
  h2co 6.1: 7.27e-5 (1.98 meV); acetone 7.0: 5.06e-5 (1.38 meV); camphor 6.1: 4.21e-5 (1.15 meV);
  butadiene_water 7.0: 1.54e-5; o2 6.1: 1.33e-5; hcfclbr 6.1: 5.1e-6. The geometry is the same
  (dNRE = 0 in these pairs: the single points read the optimized geometry; acetone FREQ.out retyped, max
  |dx| 0.0 Angstrom as printed).
- **Gaussian >= 1e-4 Eh: not the same calculation.**
  - `postscf/HF_plus` (UHF) against `ROHF_plus`: 4.58e-3 Eh (125 meV). Same "method" for the theory check
    by decision of 17/12/2026 (an open-shell ion is UHF or ROHF): two cation candidates of point 3 (ion
    choice), not of a reference role.
  - `acetaldehyde_ethanol/TD_EI` against the ground-state logs: 8.92e-4 Eh (24 meV). The last "SCF Done" of an
    external-iteration job (4 of them) is the ground state in the reaction field of the excited state, not
    the equilibrium ground state. TD_EI is type td: not a candidate of E or Z. To keep in mind for point 4:
    its "SCF energy" must never be used as the ground-state energy.
- **ZPE**: ORCA 7 acetone OPT_FREQ against FREQ 4.06e-6 Eh (0.11 meV), same scale factor; the 0.97/1.00 pairs
  (2.5e-3 Eh) are already refused by the scale-factor rule.

## 2. The ORCA optimization/single-point difference

ORCA 7 acetone, OPT_FREQ.out (final energy evaluation at the stationary point) against FREQ.out (same
geometry, same grids: GRIDX 3 with 26428 points in both):
- SCF energy before the final COSX integration: -192.786400953 and -192.786400961 Eh (8e-9 apart);
- "Exchange energy change after final integration": -2.1391e-5 and -7.1951e-5 Eh, whose difference is the
  whole 5.06e-5 Eh;
- settings that differ: TolE 1e-8 / 1e-6, Thresh 2.5e-11 / 1e-10, TCut 2.5e-12 / 1e-11 (the optimization
  runs with TightSCF-like settings, the single point with NormalSCF).

Which setting moves the final COSX correction: job 65129 (`orca_sp/`, single points at the same geometry with
NormalSCF, TightSCF, VeryTightSCF and the two thresholds crossed), still waiting for a node when this study was
committed: its result is added later. It does not change the tolerance (section 3).

## 3. Consequences for the tolerance

- The noise between two candidates of the same kind of job is below 1e-8 Eh. Differences from 5e-6 Eh up
  are differences of settings, not noise, and reach the third decimal of an energy in eV (0.001 eV =
  3.7e-5 Eh).
- A tolerance of **1e-6 Eh** (0.027 meV) sits two decades above the first group and five times below the
  smallest difference of settings: it accepts OPT + FREQ + TD of Gaussian and refuses ORCA OPT_FREQ + FREQ
  (both opt/freq, so both candidates of E) unless one is flagged.
- Any tolerance from 1e-7 to 5e-6 Eh splits the observed pairs the same way.

## 4. A side finding (for its own point, not part of D3)

The same ORCA difference exists **today** in every ORCA report with ions: I = E(SPplus, single point) -
E(reference, optimization); the two energies come from different settings, 0.14 to 1.98 meV apart in the
test data. The vertical energies of a TD job are internally consistent; the adiabatic energy subtracts two
optimizations (consistent). To size and present separately (CDFT indices, Fukui are vertical differences of
single points against the reference).
