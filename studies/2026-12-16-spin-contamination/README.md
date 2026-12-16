# Spin contamination of the SCF determinants (audit finding F-SCI-4, 16/12/2026)

Question: are the ions that give I, A, the conceptual DFT indices and the Fukui functions spin contaminated, and does the
report say so? Until this date it read `<S^2>` for the excited states of an open-shell reference only.

Values printed by the programs (Gaussian "S**2 before annihilation", ORCA "Expectation value of <S**2>"), last SCF:

| Calculations | `<S^2>` | pure spin state |
|---|---|---|
| ions of `tests/data`, B3LYP (H2O, H2CO, acetone, HCFClBr, O2; Gaussian 09, ORCA 6.1 and 7.0) | 0.7509 to 0.7596 | 0.75 |
| triplet O2, B3LYP | 2.0070 to 2.0088 | 2 |
| butadiene cation / anion, UB3LYP/6-31G(d) | 0.7667 / 0.7592 | 0.75 |
| butadiene cation / anion, UHF/6-31G(d) | **0.8805** / 0.8266 | 0.75 |

Gaussian and ORCA agree on the same ion (H2CO cation 0.7596 / 0.7596, anion 0.7534 / 0.7533).

Decisions (Thomas Cauchy, 16/12/2026):
- `<S^2>` of every open-shell log is shown under the energy table, and beside A and I for the ions;
- warning, bold value and status "approximate" beyond 0.1 from S(S+1), the limit already used for the excited states; the UHF anion of
  butadiene (+0.077) is below it, its value is shown all the same;
- nothing is left out: I, A and the Fukui functions are still given.

The value is the one without spin projection, read by cclib (attribute `spinexpect`, cclib issue #654). 54 Gaussian and ORCA logs
(cclib's data, `tests/data`, the butadiene ions) have exactly one value per SCF energy.

`butadiene.slurm`: the calculations (Gaussian 09 D.01); the Hartree-Fock logs are the test data `tests/data/gaussian/butadiene`.
