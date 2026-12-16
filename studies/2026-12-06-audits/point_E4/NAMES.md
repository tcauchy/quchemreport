# E4 commit 4: names — PROPOSAL v2 (07/12/2026), not applied

Thomas's decisions of 07/12/2026: decision B (rename the misleading names), acronyms stay in capitals
and "ES" is written in capitals; the renames cover functions, modules, attributes of the data model
and YAML keys when they mislead.

## Rule (to add to CONTRIBUTING.md, section on code style)

1. Functions, modules and variables in snake_case (PEP 8).
2. Exception: the acronyms stay in capitals as whole words, because a chemist reads them so: ES (excited
   state), MO, NTO, MEP, EDD, CD, CPL, UV, IR, CDFT, SOC, NRE, RMSD (compute_MEP_maps,
   render_IR_spectrum, compute_ES_transitions_and_EDD). Other abbreviations are spelt out
   (absorption, emission, transition_density, ground_state_dipole).
3. One word per notion: absorption (not abso), emission (not emi), reference (not ref), CPL for the
   circularly polarized luminescence (not "emission CD").
4. One prefix per layer and role: data_enrichment `compute_*` (the numbers of a section);
   report_generator `render_*` (a section of the report), `fill_*` (rows of a table);
   visualization_engine `viz_*` (one picture), `output_*` (the pictures of a section), `plot_*` (one
   matplotlib spectrum), `textfile_*` (one text file); quality_check_engine `check_*` (stops with
   ConformityError); `test_*` only for pytest.
5. A name says what the thing is or does, not a tool or a former content.
6. Values written by users in the YAML (calculation types `opt_es`, `freq_es`, modes `relevant`...)
   stay in lower case: they are typed, not read in code (no change).

## Commit 4a [refactor]: functions (about 70 names)

| Module | Now | Proposed | Why |
|---|---|---|---|
| conformity | test_package, test_formula, test_theory, test_nuclear_repulsion, test_charge, test_multiplicity, test_ground_state_presence | check_* (same end) | rule 4 |
| conformity | test_basis_and_mo_coeff | check_basis_and_MO_coefficients | rules 2, 4 |
| conceptual_dft | Fukui | fukui_function | rule 1 |
| conceptual_dft | Fdual | dual_descriptor | rule 5 |
| conceptual_dft | CDFT_Indices, CDFT_plus_Indices, CDFT_minus_Indices | CDFT_indices, CDFT_plus_indices, CDFT_minus_indices | rule 1 |
| calc_orb | MO | MOs_on_grid | rule 5 |
| electrostatic_potential | Potential | MEP_on_grid | rule 5 (returns the density and the MEP) |
| transition_densities | TD | ES_densities | rule 5 (EDD, transition density, CT indices; "TD" reads as the calculation) |
| TD2UVvis | GaussianSpectrum | gaussian_spectrum | rule 1 |
| TD2UVvis | CDheights | CD_heights | rule 1 |
| data_enrichment excited_states | compute_es_Abso_and_CD_spectrum, compute_es_transitions_and_EDD | compute_ES_absorption_and_CD_spectrum, compute_ES_transitions_and_EDD | rules 2, 3 |
| data_enrichment optimized_excited_states | compute_optimized_es_emi_and_CPL_spectrum, compute_optimized_es_transitions_and_EDD | compute_optimized_ES_emission_and_CPL_spectrum, compute_optimized_ES_transitions_and_EDD | rules 2, 3 |
| visu_mayavi | CalcCutOff | iso_values | rules 1, 5 (replaced later by the iso-value point) |
| visu_plots | absoUV, absoCD, emiUV, emiCD, phospho | plot_absorption, plot_CD, plot_emission, plot_CPL, plot_phosphorescence | rules 3, 4 (emiCD draws the CPL) |
| visu_txt | textfile_UV, textfile_CD, textfile_emiUV, textfile_emiCD | textfile_absorption, textfile_absorption_and_CD, textfile_emission, textfile_emission_and_CPL | rule 3 |
| visualization wavefunction / reactivity / excited_states / molecule | viz_Potential, viz_Fukui, viz_Fdual, viz_TDEN, viz_TDIP, viz_GSDIP | viz_MEP, viz_fukui_function, viz_dual_descriptor, viz_transition_density, viz_transition_dipole, viz_ground_state_dipole | rules 2, 3, 5 |
| generate_visualization | output_es_absorption_and_CD_spectrum | output_ES_absorption_and_CD_spectrum | rule 2 |
| generate_visualization | output_es_EDD_OIF_DIP | output_ES_EDD_and_transition_density | rule 5 (the OIF and DIP pictures were removed on 06/12) |
| generate_visualization | output_optimized_es_EDD_DIP | output_optimized_ES_EDD | rule 5 |
| generate_visualization | output_optimized_es_absorption_and_CD_spectrum | output_optimized_ES_emission_and_CPL_spectrum | rule 5 (it draws the emission and the CPL) |
| generate_visualization | output_MO_diagrams_clean | output_MO_diagrams | rule 5 |
| report excited_states | render_es_absorption_and_CD_spectrum, render_es_EDD, render_es_nto, render_es_soc, render_es_transitions | render_ES_absorption_and_CD_spectrum, render_ES_EDD, render_ES_NTO, render_ES_SOC, render_ES_transitions | rule 2 |
| report optimized_excited_states | render_optimized_es_CPL_spectrum, render_optimized_es_EDD, render_optimized_es_emission_spectrum, render_optimized_es_transitions | render_optimized_ES_* (same end) | rule 2 |
| report wavefunction / molecule | render_ref_MEP_maps, render_ref_MO_diagram, render_ref_molecule_representation, render_ref_population_analysis | render_reference_* | rule 3 |
| config | has_es_type | has_ES_type | rule 2 |

Local variables of these functions follow (added_es_abso_and_cd -> added_ES_absorption_and_CD...).

## Commit 4b [refactor]: modules

| Now | Proposed | Why |
|---|---|---|
| data_enrichment/TD2UVvis.py | data_enrichment/spectrum.py | rule 1; it makes every spectrum (absorption, CD, emission, CPL, phosphorescence), not only UV-vis from TD |
| data_enrichment/calc_orb.py | data_enrichment/orbitals_on_grid.py | rule 5 |
| data_enrichment/transition_densities.py | unchanged | correct name (EDD and transition densities) |
| config/YAML_loader.py | config/yaml_loader.py | rule 1 |
| visualization_engine/visu_mayavi.py | visualization_engine/scene.py | rule 5 (scene, iso-surfaces and pictures; Mayavi is the tool) |
| visualization_engine/visu_plots.py | visualization_engine/spectrum_plots.py | rule 5 |
| visualization_engine/visu_txt.py | visualization_engine/spectrum_text.py | rule 5 (it writes the spectra as text files) |

About 120 import lines (package and tests); docs (architecture C4 included).

## Commit 4c [refactor]: attributes of the data model (ComputedData, ComputeFlags)

| Where | Now | Proposed | Why |
|---|---|---|---|
| compute_flags | compute_es_Abso_spectrum, compute_es_CD_spectrum, compute_es_transitions_and_EDD, compute_es_nto | compute_ES_absorption_spectrum, compute_ES_CD_spectrum, compute_ES_transitions_and_EDD, compute_ES_NTO | rules 2, 3 |
| compute_flags | compute_optimized_es_emi_spectrum, compute_optimized_es_CPL_spectrum, compute_optimized_es_transitions_and_EDD | compute_optimized_ES_emission_spectrum, compute_optimized_ES_CPL_spectrum, compute_optimized_ES_transitions_and_EDD | rules 2, 3 |
| derived.reactivity.fukui_functions | SP_plus, SP_minus, dual | f_plus, f_minus, dual_descriptor | rule 5: they hold the Fukui functions f+ and f-, not the single points |
| FukuiData | rho_voxels | voxels | rule 5: a density difference (f+, f-, dual descriptor), not rho |
| derived.excited_states / optimized_excited_states | TD_output | ES_densities | rule 5 (EDD, transition density and CT indices of each state, output of ES_densities) |
| derived.excited_states | abso_spectrum | absorption_spectrum | rule 3 |
| derived.optimized_excited_states | emi_spectrum | emission_spectrum | rule 3 |
| results.wavefunction | fplus_lambda_hirshfeld, fminus_lambda_hirshfeld, fdual_lambda_hirshfeld (and _mulliken) | condensed_fplus_hirshfeld, condensed_fminus_hirshfeld, condensed_dual_hirshfeld (and _mulliken) | rule 5: condensed Fukui indices per atom; "lambda" means nothing here |
| results.wavefunction | Khi | Chi | rule 5: electronegativity chi (Khi is the French spelling) |
| molecule | smi | smiles | rule 5 |

Left as they are: the et_* fields (cclib's names, documented there), Tozer_lambda (the Lambda index of
Peach and Tozer), A, I, Eta, Omega, DeltaN (the symbols of conceptual DFT), OPT_DONE.
Not in this point: the condensed Fukui indices and the CDFT indices are computed values stored under
`results` (read from logs); moving them to `derived` is a change of structure, not of name.
The data model is not written to any file read by users (no JSON export; utility_services/JSON_units.txt
is read by no code: dead file, removed in 4c), so these renames change no output.

## Output file names (with the PDF name, separate [presentation] commit)

The names of the files in the report folder are seen by users: they change with the PDF name, not in 4c.
`<name>_<verbosity>_report.txt.pdf` -> `<name>_<verbosity>_report.pdf` (and .tex);
img-fukui-SP_plus.png / img-fukui-SP_minus.png / img-Fdual.png -> img-fukui-f_plus.png /
img-fukui-f_minus.png / img-dual_descriptor.png. Snapshots files.json regenerated in a following commit.

## Commit 4d [refactor]: YAML key

| Now | Proposed | Why |
|---|---|---|
| common_solver | program | rule 5: it is the quantum chemistry program of the logs (gaussian, orca); "solver" reads as a numerical solver or as the solvent |

The old key stays accepted (pydantic alias), with a note in quchemreport.log; docs and the example
YAML files are updated; a script for the lumomat YAML files is prepared (deployed by Thomas, as on 04/12).
Every other YAML key was read again: none misleads (output.include.*, colors, selection,
image_grid_reduction_sensitive...).

## Checks

Fast tests after each commit; slow tests and snapshots on each commit in a frozen worktree: the
reports and the file names must be identical (4a-4d change no output).
