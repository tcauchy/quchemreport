# Calibrations of 26 and 27/11/2026, comparison with ORCA 7.0 (12/12/2026): the evidence cited by the code

Studies made with Claude (Anthropic) as a coding agent; the decisions are Thomas Cauchy's. Scripts and text results
only: logs, grids, meshes and pictures are not kept. Paths, and the names of the modules of the time (`calc_orb`,
`visu_mayavi`...), are those of the day of each study.

| Folder | Question | Result, where it is used |
|---|---|---|
| `mep_topology/` | which extrema of the MEP to report, which ones are equivalent | topological prominence 0.5 kcal/mol, equivalence 0.3 kcal/mol: `data_enrichment/mep_surface.py` |
| `state_selection/` | which excited states to show | `data_enrichment/state_selection.py` (results in its docstring) |
| `transition_dipole/` | transition density and dipole from the printed amplitudes, against the dipoles of Gaussian | `data_enrichment/chiroptics.py`, `transition_densities.py` (results in their comments) |
| `povray/` | lights and colours of the pictures: VTK against POV-Ray, colour-vision deficiency of the colour pairs | `visualization_engine/povray.py` (results in its docstring) |
| `orca7/` | are ORCA 7.0 logs read as ORCA 6.1 logs, is the report the same | yes within the numerical noise (`FINDINGS.md`); `quality_check_engine/conformity.py` (program versions) |

`mep_topology/`: 146 Gaussian calculations of the laboratory, numbered (`molecule NNN`); their names are not
published. `analyse.txt` uses the tolerance kept (0.3 kcal/mol: 3928 extrema in 3120 groups), `analyse_0.1.txt` and
`analyse_1.0.txt` the two others compared.

`state_selection/`: [6]helicene (PBE0/6-31G(d), 40 singlets and 20 triplets, starting geometry given), a push-pull dye
of the laboratory (30 singlets, input not published), acetone and CHFClBr.

`transition_dipole/`: acetone and CHFClBr, PBE0/6-31G(d) full TD-DFT with every amplitude printed (IOp(9/40=4));
20 states within 1.4 degrees and 2 % of the dipoles printed by Gaussian.
