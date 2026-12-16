# ORCA 6.1 vs 7.0 on the tutorial molecules (12/12/2026)

Jobs 62825 (acetone) and 62826 (camphor), gn01, 4 MPI each, same inputs for both versions
(`series.slurm`). All 24 runs terminated normally. Reading compared with `compare_reading.py`
(outputs `compare_acetone.txt`, `compare_camphor.txt`).

## Timings (s, wall)

| molecule | job | 6.1 | 7.0 |
|---|---|---:|---:|
| acetone | OPT_FREQ | 334 | 306 |
| acetone | TD | 56 | 53 |
| acetone | TD_T | 71 | 63 |
| acetone | TD_SOC | 75 | 78 |
| acetone | SPplus | 41 | 57 |
| acetone | SPminus | 47 | 46 |
| acetone | OPT_ES1 | 1703 | 1765 |
| acetone | OPT_ET1 | 1824 | 1755 |
| acetone | OPT_ET1_SOC | 169 | 161 |
| camphor | OPT_FREQ | 2062 | 2108 |
| camphor | TD | 190 | 170 |
| camphor | OPT_ES1 | 2415 | 2327 |

Same cost within node noise (two jobs shared gn01; single runs, no repeat).

## Reading

- cclib: same attributes and shapes for every pair; nothing parsed in one version only.
- QuChemReport LogData: same leaves filled in every pair; `package_version` '6.1.0.post0' vs '7.0.0'.
- Energies: SCF rel. diff <= 4e-7, excitation energies <= 2.3e-5, frequencies <= 5e-5.
- Relative differences of 2.0 (MO coefficients, normal-mode displacements, transition
  amplitudes, transition dipoles of OPT_ET1) are sign flips: arbitrary phase, not a reading error.
- SOC: state compositions differ slightly (acetone TD_SOC, T3 M_S=0 weight 0.199 -> 0.191),
  consistent with the ORCA 7.0 changelog (SOMF default now follows the SCF approximation).
  A program change, not a reading change.

Conclusion: ORCA 7.0 logs of these job types read as ORCA 6.1 logs. Not checked yet: a full
report run on the 7.0 logs, MOIST solvation (see `moist/FINDINGS.md`, open).

## Full report, ORCA 6.1 vs 7.0 logs (job 62831, 12/12/2026)

Every part on (`report/acetone_v61.yaml`, `report/acetone_v70.yaml`: the 9 logs of each version),
installed QuChemReport 65849f5, cn02, one after the other: both exit 0 (1110 s and 1019 s), the same
110 files, the same warnings and notes (two notes differ in the 3rd digit: distance to the mirror image
2.8e-4 / 2.9e-4 A, R 0.85 / 0.86). JSON exports compared by `report/compare_json.py`
(`report/compare_json.txt`, absolute values by `report/detail.py`): same keys, same lengths, 2617
numbers; apart from the program version and the provenance, the largest differences are
- transition dipoles: sign flips (arbitrary phase), as in the reading comparison;
- rotatory strengths (acetone is achiral, so these are noise): 0.016e-40 cgs at most (-4.173 / -4.188);
- frequencies: 0.15 cm-1 at most (lowest mode, 24.34 / 24.19 cm-1); IR intensities: the two
  quasi-degenerate CH3 bending modes at 1435.5 and 1435.7 cm-1 share 24.05 km/mol differently
  (21.07 + 2.98 vs 21.34 + 2.71);
- phosphorescence rates and lifetime: 0.4 % (SOMF default of ORCA 7.0);
- energies, oscillator strengths, orbitals, MEP, thermochemistry: <= 2e-3 relative, 5e-4 eV at most.
Conclusion: a full report from ORCA 7.0 logs is the same as from ORCA 6.1 logs, within the numerical
noise of the program. The ORCA 6.1 vs 7.0 point is closed (MOIST: cclib fix, see moist/FINDINGS.md).
