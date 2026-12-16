
## quchemreport/config/YAML_loader.py (8 lines)

- `load_yaml_config` (l. 8-40): 8 lines, 30, 31, 32, 33, 37, 38, 39, 40

## quchemreport/config/config.py (38 lines)

- `check_file_exists` (l. 40-44): 1 lines, 43
- `validate_type_values` (l. 47-60): 3 lines, 52, 55, 59
- `check_excited_state_number` (l. 63-76): 3 lines, 70, 72, 75
- `method_consistency_must_be_valid` (l. 93-98): 1 lines, 97
- `check_identification_values` (l. 108-117): 2 lines, 112, 116
- `check_mo_list_if_needed` (l. 129-133): 1 lines, 132
- `mode_must_be_valid` (l. 181-186): 1 lines, 185
- `states_as_names` (l. 189-197): 1 lines, 192
- `check_first_n_if_needed` (l. 200-207): 4 lines, 203, 204, 205, 206
- `selection_required_if_transitions_or_edd` (l. 236-244): 1 lines, 240
- `parse_color` (l. 317-329): 1 lines, 320
- `validate_spectrum_range` (l. 390-396) **never called**: 5 lines, 392, 393, 394, 395, 396
- `validate_spectrum_axis` (l. 452-458): 2 lines, 457, 458
- `validate_spectrum_secondary_axis` (l. 461-470): 5 lines, 465, 466, 467, 468, 469
- `check_spectrum_axes` (l. 473-478): 1 lines, 476
- `validate_format` (l. 481-487): 1 lines, 486
- `validate_verbosity` (l. 490-496): 1 lines, 495
- `level_must_be_valid` (l. 505-510): 1 lines, 509
- `normalize_and_validate_solver` (l. 535-542): 2 lines, 538, 541
- `logfiles_must_not_be_empty` (l. 545-549): 1 lines, 548

## quchemreport/data_enrichment/calc_orb.py (75 lines)

- module level: lines [31, 33, 35]
- `electron_count_error` (l. 58-73): 1 lines, 64
- `_mo_index` (l. 76-84): 1 lines, 82
- `_init_ORB_grid` (l. 89-131) **never called**: 8 lines, 106, 109, 112, 114, 115, 117, 123, 131
- `MO` (l. 134-196): 19 lines, 166, 167, 171, 172, 173, 175, 177, 178, 179, 180, 181, 183, 184, 185, 186, 188, 189, 194, 196
- `nto_pair` (l. 199-222): 8 lines, 206, 213, 214, 215, 216, 220, 221, 222
- `_density_difference_MOs` (l. 226-282): 4 lines, 263, 265, 272, 274
- `_amplitude_matrices` (l. 309-325): 1 lines, 315
- `transition_orbital_pairs` (l. 340-356): 1 lines, 354
- `_orbitals_on_grid` (l. 376-391): 7 lines, 383, 384, 385, 386, 387, 388, 390
- `difference_density` (l. 394-412): 1 lines, 409
- `transition_density` (l. 415-426): 1 lines, 422
- `TD` (l. 437-572): 6 lines, 514, 515, 522, 523, 561, 562
- `Potential` (l. 576-668): 3 lines, 617, 618, 619
- `Fukui` (l. 753-835): 6 lines, 796, 797, 798, 799, 800, 828
- `Fdual` (l. 838-877): 2 lines, 858, 859
- `CDFT_plus_Indices` (l. 880-933): 1 lines, 912
- `CDFT_minus_Indices` (l. 937-989): 1 lines, 968
- `CDFT_Indices` (l. 992-1079): 1 lines, 1016

## quchemreport/data_enrichment/compute.py (150 lines)

- `normalize_et_energies_format` (l. 53-83): 5 lines, 72, 73, 74, 80, 83
- `compute_MO_labels_and_indexes` (l. 93-194): 5 lines, 125, 137, 144, 146, 152
- `compute_molecule_representations` (l. 309-353): 1 lines, 334
- `degenerate_partners` (l. 385-389): 1 lines, 388
- `rotatory_strengths_velocity` (l. 475-503): 3 lines, 495, 500, 501
- `dipole_angle` (l. 518-527): 2 lines, 522, 526
- `transition_dipole` (l. 530-570): 3 lines, 552, 559, 560
- `compute_MO_diagrams` (l. 572-647): 9 lines, 598, 605, 607, 608, 610, 611, 612, 613, 617
- `compute_MEP_worker_direct` (l. 649-655): 2 lines, 654, 655
- `compute_MEP_worker` (l. 657-663) **never called**: 5 lines, 659, 660, 661, 662, 663
- `compute_MEP_maps` (l. 668-780): 37 lines, 702, 703, 709, 710, 711, 713, 715, 716, 717, 718, 719, 721, 722, 724, 725, 726, 727, 728, 731, 732, 733, 734, 735, 736, 737 ...
- `compute_fukui_functions` (l. 874-965): 4 lines, 898, 899, 903, 904
- `compute_reactivity` (l. 968-1035): 4 lines, 1003, 1004, 1009, 1010
- `select_excited_states_indices` (l. 1043-1144): 10 lines, 1081, 1103, 1111, 1126, 1127, 1133, 1134, 1138, 1139, 1144
- `compute_es_Abso_and_CD_spectrum` (l. 1147-1208): 6 lines, 1163, 1164, 1166, 1177, 1186, 1189
- `compute_es_transitions_and_EDD` (l. 1211-1371): 13 lines, 1250, 1253, 1254, 1259, 1261, 1266, 1268, 1295, 1296, 1297, 1331, 1332, 1345
- `compute_nto_states` (l. 1374-1455): 16 lines, 1395, 1396, 1399, 1400, 1413, 1415, 1418, 1423, 1424, 1425, 1427, 1428, 1432, 1433, 1452, 1453
- `compute_excited_states` (l. 1458-1515): 1 lines, 1483
- `_td_orbitals` (l. 1518-1536): 1 lines, 1536
- `compute_optimized_es_emi_and_CPL_spectrum` (l. 1539-1603): 5 lines, 1561, 1568, 1569, 1570, 1579
- `compute_phosphorescence` (l. 1611-1653): 3 lines, 1636, 1642, 1643
- `compute_optimized_es_transitions_and_EDD` (l. 1656-1766): 12 lines, 1675, 1684, 1691, 1692, 1693, 1698, 1699, 1721, 1722, 1732, 1733, 1752
- `compute_optimized_excited_states` (l. 1769-1838): 2 lines, 1831, 1832

## quchemreport/data_enrichment/compute_flags.py (5 lines)

- `resolve_compute_flags` (l. 73-120): 5 lines, 100, 102, 108, 114, 115

## quchemreport/data_enrichment/json2orbkit.py (125 lines)

- module level: lines [10, 11, 13, 14, 15, 16, 17, 18, 22, 24, 26]
- `convert_data` (l. 28-239) **never called**: 114 lines, 28, 48, 49, 50, 53, 54, 55, 57, 59, 65, 73, 74, 75, 76, 79, 82, 83, 84, 85, 90, 91, 92, 95, 97, 101 ...

## quchemreport/data_enrichment/mep_surface.py (3 lines)

- `isosurface` (l. 109-131): 1 lines, 128
- `mep_surface_extrema` (l. 237-299): 1 lines, 255
- `merge_rings` (l. 302-345): 1 lines, 315

## quchemreport/data_enrichment/nto.py (4 lines)

- `build_nto_pairs` (l. 15-65): 4 lines, 23, 28, 30, 49

## quchemreport/data_enrichment/plotUVvis.py (17 lines)

- module level: lines [3, 4]
- `GaussianSpectrum` (l. 6-28) **never called**: 15 lines, 6, 12, 13, 14, 15, 16, 17, 19, 20, 21, 22, 23, 25, 27, 28

## quchemreport/data_enrichment/qmckl_backend.py (7 lines)

- `_parse_m` (l. 92-97): 1 lines, 96
- `mo_coefficients` (l. 123-131): 1 lines, 129
- `occupations` (l. 134-153): 3 lines, 150, 151, 152
- `__init__` (l. 159-250): 2 lines, 184, 225

## quchemreport/data_enrichment/state_selection.py (4 lines)

- `_index_of` (l. 85-94): 3 lines, 89, 90, 94
- `relevant_states` (l. 97-180): 1 lines, 128

## quchemreport/execution_engine/engine.py (3 lines)

- `run` (l. 22-95): 3 lines, 61, 75, 76

## quchemreport/execution_engine/output_folder.py (1 lines)

- `resolve_output_folder` (l. 55-101): 1 lines, 82

## quchemreport/parser_engine/scanlog.py (81 lines)

- `split_logfile_gaussian` (l. 41-109): 5 lines, 74, 94, 101, 105, 107
- `split_logfile_gamess` (l. 112-127) **never called**: 10 lines, 114, 116, 118, 119, 121, 122, 123, 124, 125, 127
- `split_logfile_orca` (l. 130-202): 4 lines, 163, 187, 194, 200
- `split_logfile` (l. 205-257): 8 lines, 228, 248, 252, 253, 254, 255, 256, 257
- `unsupported_solver` (l. 230-231) **never called**: 1 lines, 231
- `_try_key_insertion` (l. 289-307) **never called**: 14 lines, 292, 293, 294, 295, 296, 297, 298, 299, 300, 301, 304, 305, 306, 307
- `try_update_value` (l. 310-370): 5 lines, 351, 356, 363, 366, 370
- `general_param_subsection` (l. 374-447): 10 lines, 383, 384, 385, 386, 389, 390, 396, 401, 436, 437
- `wavefunction_results_subsection` (l. 513-599): 2 lines, 571, 573
- `_electronic_thermal_energy` (l. 612-638): 1 lines, 628
- `_orca_functional` (l. 653-704): 1 lines, 675
- `molecule_section` (l. 764-795): 2 lines, 793, 794
- `_unrestricted_states` (l. 906-933): 3 lines, 922, 929, 930
- `quality_check_lvl2` (l. 936-965): 7 lines, 946, 960, 961, 962, 963, 964, 965
- `process_logfile` (l. 968-1044): 8 lines, 1003, 1008, 1009, 1010, 1016, 1020, 1026, 1029

## quchemreport/parser_engine/sparse.py (14 lines)

- module level: lines [5, 6, 7]
- `sparse` (l. 9-27) **never called**: 11 lines, 9, 13, 14, 16, 18, 19, 20, 22, 23, 25, 27

## quchemreport/quality_check_engine/conformity.py (50 lines)

- `extract_data_models` (l. 74-191): 2 lines, 128, 168
- `test_package` (l. 193-216): 6 lines, 209, 210, 211, 212, 215, 216
- `test_formula` (l. 219-241): 4 lines, 228, 239, 240, 241
- `test_nuclear_repulsion` (l. 297-316): 5 lines, 310, 311, 312, 313, 314
- `test_charge` (l. 327-347): 5 lines, 338, 339, 340, 341, 342
- `test_multiplicity` (l. 351-371): 7 lines, 361, 362, 364, 365, 366, 368, 369
- `test_ground_state_presence` (l. 375-392): 2 lines, 389, 390
- `run_selected_tests` (l. 395-424): 2 lines, 423, 424
- `compare_refs` (l. 427-432) **never called**: 1 lines, 432
- `select_reference_log` (l. 435-468): 6 lines, 457, 458, 459, 463, 464, 465
- `reference_model_index` (l. 471-494): 2 lines, 491, 492
- `same_geometry` (l. 497-518): 1 lines, 516
- `select_reference_data` (l. 521-587): 1 lines, 569
- `test_basis_and_mo_coeff` (l. 590-679): 6 lines, 655, 662, 666, 672, 673, 677

## quchemreport/report_generator/generate_report.py (148 lines)

- `add_row_filter` (l. 47-55) **never called**: 2 lines, 49, 55
- `content_box` (l. 64-85): 2 lines, 80, 84
- `trimmed_ratio` (l. 107-116): 1 lines, 111
- `figure_two_col` (l. 151-164) **never called**: 11 lines, 153, 154, 156, 157, 158, 159, 160, 161, 162, 163, 164
- `figure_grid` (l. 181-262): 1 lines, 213
- `generate_empty_document` (l. 279-348): 4 lines, 343, 344, 345, 346
- `render_ref_molecule_representation` (l. 351-369): 2 lines, 365, 366
- `topology_figure` (l. 372-380): 1 lines, 377
- `render_grouped_values_with_logs` (l. 383-451): 13 lines, 429, 430, 433, 434, 435, 436, 437, 438, 441, 448, 449, 450, 451
- `optimized_state_name` (l. 494-506): 3 lines, 498, 504, 506
- `excited_states_count` (l. 509-522): 1 lines, 512
- `logfile_rows` (l. 525-571): 1 lines, 556
- `fill_logfiles_details_section` (l. 574-611): 3 lines, 608, 610, 611
- `render_molecule_identification` (l. 614-676): 1 lines, 644
- `coordinates_title` (l. 732-736): 1 lines, 735
- `geometry_groups` (l. 744-771): 1 lines, 763
- `program_label` (l. 818-832): 1 lines, 824
- `fill_computational_details_section` (l. 856-901): 1 lines, 898
- `render_log_specific_table` (l. 904-973): 3 lines, 934, 939, 951
- `render_energies` (l. 1019-1093): 2 lines, 1048, 1071
- `render_ref_MO_diagram` (l. 1096-1170): 16 lines, 1117, 1129, 1136, 1137, 1138, 1139, 1140, 1141, 1142, 1143, 1144, 1145, 1146, 1147, 1157, 1160
- `degenerate_note` (l. 1173-1197): 1 lines, 1181
- `_orbital_name` (l. 1200-1204): 1 lines, 1204
- `render_ref_MEP_maps` (l. 1207-1278): 7 lines, 1228, 1253, 1254, 1258, 1263, 1264, 1278
- `render_MEP_extrema_table` (l. 1281-1341): 2 lines, 1296, 1339
- `render_ref_population_analysis` (l. 1344-1447): 3 lines, 1355, 1378, 1382
- `render_thermo_data` (l. 1485-1585): 1 lines, 1558
- `render_IR_spectrum` (l. 1588-1672): 7 lines, 1643, 1644, 1645, 1648, 1649, 1651, 1652
- `render_CDFT_global_indices` (l. 1697-1741): 2 lines, 1707, 1725
- `fukui_table_atoms` (l. 1751-1768): 1 lines, 1761
- `render_fukui_table` (l. 1771-1799): 2 lines, 1779, 1798
- `render_condensed_fukui_functions` (l. 1802-1851): 1 lines, 1831
- `render_fukui_functions` (l. 1854-1905): 1 lines, 1876
- `selection_note` (l. 2026-2044): 1 lines, 2042
- `render_excited_state_transitions_table` (l. 2047-2226): 8 lines, 2075, 2103, 2130, 2131, 2188, 2189, 2212, 2214
- `render_es_EDD` (l. 2331-2403): 1 lines, 2351
- `incomplete_amplitudes_warning` (l. 2406-2436): 2 lines, 2421, 2425
- `transition_density_caption` (l. 2439-2468): 1 lines, 2466
- `render_transition_densities` (l. 2500-2552): 3 lines, 2515, 2525, 2540
- `render_es_nto` (l. 2555-2625): 3 lines, 2603, 2618, 2619
- `render_optimized_es_transitions` (l. 2783-2823): 2 lines, 2804, 2806
- `render_optimized_es_CPL_spectrum` (l. 2873-2921): 4 lines, 2907, 2909, 2910, 2911
- `render_optimized_es_EDD` (l. 2924-2998): 3 lines, 2933, 2951, 2960
- `fill_additional_molecule_representations_section` (l. 3039-3075): 15 lines, 3047, 3053, 3055, 3056, 3059, 3060, 3062, 3065, 3066, 3068, 3070, 3071, 3072, 3074, 3075
- `fill_atomic_coordinates_section` (l. 3084-3090): 1 lines, 3087
- `render_report_document` (l. 3093-3159): 4 lines, 3120, 3124, 3128, 3159

## quchemreport/utility_services/computed_data.py (2 lines)

- `init_dataclass` (l. 369-406): 1 lines, 385
- `init_computed_data` (l. 409-424): 1 lines, 422

## quchemreport/utility_services/molecule_graph.py (6 lines)

- `symmetry_classes` (l. 97-127): 2 lines, 126, 127
- `_failure_reason` (l. 194-203): 4 lines, 198, 201, 202, 203

## quchemreport/utility_services/turbo_colormap.py (11 lines)

- module level: lines [11]
- `interpolate` (l. 21-29) **never called**: 6 lines, 21, 23, 24, 25, 26, 27
- `interpolate_or_clip` (l. 31-35) **never called**: 4 lines, 31, 33, 34, 35

## quchemreport/utility_services/units.py (1 lines)

- `nm2wnb` (l. 15-18) **never called**: 1 lines, 18

## quchemreport/visualization_engine/camera.py (2 lines)

- `_front` (l. 175-183): 1 lines, 178
- `_up` (l. 186-193): 1 lines, 193

## quchemreport/visualization_engine/generate_visualization.py (19 lines)

- `output_MO_diagrams_clean` (l. 97-157): 4 lines, 117, 128, 131, 142
- `output_MEP_maps` (l. 160-206): 1 lines, 176
- `output_fukui_functions` (l. 209-313): 1 lines, 225
- `output_es_EDD_OIF_DIP` (l. 379-477): 1 lines, 424
- `output_optimized_es_absorption_and_CD_spectrum` (l. 480-563): 6 lines, 504, 515, 519, 520, 521, 529
- `output_optimized_es_EDD_DIP` (l. 566-690): 5 lines, 586, 599, 606, 630, 636
- `output_nto_images` (l. 693-717): 1 lines, 699

## quchemreport/visualization_engine/povray.py (8 lines)

- `_warn_once` (l. 79-82) **never called**: 3 lines, 80, 81, 82
- `export` (l. 115-177): 1 lines, 133
- `render` (l. 180-186): 1 lines, 186
- `save` (l. 189-207): 3 lines, 201, 202, 203

## quchemreport/visualization_engine/visu_mayavi.py (16 lines)

- `_reduce_values` (l. 124-131): 1 lines, 127
- `_init_scene` (l. 185-251): 1 lines, 215
- `set_camera_views` (l. 258-263): 1 lines, 262
- `fit_camera` (l. 329-382): 2 lines, 350, 368
- `write_labels` (l. 413-466): 1 lines, 420
- `viz_topology` (l. 633-660): 1 lines, 654
- `viz_MO` (l. 663-707): 1 lines, 694
- `write_legend` (l. 900-918): 1 lines, 904
- `viz_dip` (l. 990-1027): 1 lines, 1017
- `_extrema_labels` (l. 1082-1104): 3 lines, 1086, 1096, 1101
- `_draw_extrema` (l. 1107-1117): 1 lines, 1112
- `viz_Potential` (l. 1121-1194): 2 lines, 1160, 1174

## quchemreport/visualization_engine/visu_plots.py (5 lines)

- `nice_ticks` (l. 103-133): 2 lines, 125, 128
- `view_range_cm` (l. 136-149): 1 lines, 147
- `jablonski` (l. 372-441): 2 lines, 406, 407
