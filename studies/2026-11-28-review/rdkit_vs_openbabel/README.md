# RDKit instead of Open Babel: effect on bonds and MEP symmetry classes (2026-11-28)

Corpus: the 146 meshes of the MEP topology study (`validation/calculs_20261127/mep_topology/mesh`,
elements H C N O F S Cl Br I Cu Zn Pt; compounds of the laboratory, numbered, names not published). Environment: /applis/conda_envs/quchemreport
(RDKit 2025.3.6, Open Babel 3 of the env). Run under `xvfb-run` (imports of quchemreport).

| Script | Result |
|---|---|
| `compare_bonds.py` | Bonds: Open Babel `ConnectTheDots` vs RDKit `DetermineConnectivity` (covFactor 1.3): identical for 146/146 molecules (6269 bonds) |
| `compare_classes.py` | Atom classes: `OBGraphSym` vs `CanonicalRankAtoms(breakTies=False)` on RDKit bonds: same partition for 144/146 (without chirality; 140/146 with) |
| `diff_classes.py` | The 2 differences (molecules 031 and 032): RDKit puts together atoms equivalent in the graph but not in the geometry (CF3 groups, O and C of two arms in different conformations; distance fingerprints differ by 0.8-3.1 Å); Open Babel separates them |
| `impact_groups.py` | `mep_surface_extrema` rerun on the two meshes with both classes: identical tables (60 extrema / 55 groups; 26 / 25): the 0.3 kcal/mol tolerance on V keeps those extrema apart |
| `compare_ids2.py` (`xargs -P 16`, one molecule per process, 60 s limit) → `ids2.jsonl` | InChI / SMILES / mass. Open Babel as in scanlog (xyz, charge not given) vs RDKit `DetermineBonds(charge)`. RDKit fails for 61/146: 52 "charge does not match" (ions, radicals), 8 metals (Cu, Zn: IndexError), 1 timeout > 60 s (a molecule of 85 atoms). Neutral molecules: 83/91 succeed, InChI identical 82/83 (the other one: RDKit adds a C=C geometry layer `/b6-5+` on a TS). Ions: Open Babel's InChI has no charge layer (`/q+1` missing), RDKit's has it. Mass: identical for neutrals; ions differ by the electron mass (RDKit counts electrons). SMILES: same molecule but a different canonical form (each toolkit has its own), identical strings 14/83. RDKit connectivity only (no bond orders): always works but InChI wrong (all single bonds) |

## Commit A ([refactor]: bonds, classes and formula through RDKit) — checks of 2026-11-28
- `dump_logdata.py` + `compare_logdata.py`: LogData of every log of tests/data with 08f9220 and with the
  new code: 70/70 models identical except the removed fields (one log fails to parse with both).
- Fast tests 229 passed (11 new in tests/test_molecule_graph.py); slow tests 10 passed (job 60295, cn04).
- `run/`: acetone report (validation/calculs_20261127/selection/rapports/acetone.yaml) with 08f9220 and the
  new code in the same job (60294, gn02, 16 threads): `compare_reports.py`: 63/63 files identical (.tex,
  spectra, pictures to the pixel; PDF not compared); 197 s and 199 s.
- Found on the way: RDKit's XYZ text reader depends on the locale (fr_FR once Qt is started: no bond);
  the molecule is now built atom by atom (test_bonds_do_not_depend_on_the_locale). Known error OB1
  (formula without charge for |charge| ≥ 3) added to docs/known_errors.md.

## Commit B ([science]: InChI, SMILES and mass by RDKit, Open Babel removed) — checks of 2026-11-28
- `cap.py` → `cap.jsonl`: maxIterations of DetermineBondOrders on the 146 molecules: 10^4, 10^5, 10^6
  all give the same 85 successes as no limit; at most 1.6 / 7.3 / 38.6 s; the 85-atom molecule stops
  at once instead of running > 60 s. Chosen: 10^5.
- `compare_ids_testdata.py` (LogData of 08f9220 vs RDKit identifiers on the same geometries, 70 models of
  tests/data): InChI identical 64/70; the 6 others are radical ions (H2CO+/−, H2O+/− Gaussian and ORCA):
  Open Babel gave the InChI of the neutral molecule, RDKit gives none and the reason. Mass of ions:
  ± one electron mass (0.00055 Da). Single atoms (He, Ne) first failed in RDKit: handled apart.
  SMILES spelling changes only (CC(=O)C → CC(C)=O...). Open Babel's SMILES even depended on the
  context: radical forms (C[C]([O])C) in this batch script, CC(=O)C in the real reports.
- LogData of tests/data: identical to 08f9220 except the removed fields (inchi, smi, monoisotopic_mass
  moved to ComputedData).
- Acetone report (job 60296, gn02): 62/63 files identical; the only difference is the SMILES line
  (CC(=O)C → CC(C)=O). 191 s (old) vs 205 s (new) on the same node.
- Fast tests 233 + 4 new passed; slow tests 10 passed (job 60297), rerun on the final code (single atom):
  job 60298.
