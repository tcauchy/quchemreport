# Review of 28/11/2026: the evidence cited by the code

The full review of QuChemReport started on 28/11/2026 (findings 1.x, steps 0 to 12), carried out with Claude
(Anthropic) as a coding agent and approved point by point by Thomas Cauchy. Each folder holds the scripts and the
text results of one point that the code, the tests or the documentation cite; the README or FINDINGS of the folder
says what was measured, on which logs, and what was decided. Logs, grids, pictures and reports are not kept
here (they are rebuilt by the scripts from `tests/data` or the inputs they name); paths in the scripts are those
of the maintainer's cluster. Papers are cited (docs/references.md), never copied.

| Folder | Point | Decision or code |
|---|---|---|
| `references/` | step 0: reference runs, tolerances, coverage | snapshot tests (`tests/snapshot.py`, `tests/README.md`) |
| `point_1.5/` | Fukui functions from a rotated single point (28/11) | `tests/test_fukui_orientation.py` |
| `point_formulas/` | formulas against their papers (08/12) | Lambda, NTO, CDFT docstrings; `docs/references.md` |
| `point_solvent/` | medium of the reference and of the ions (04/12) | `docs/decisions/2026-12-04-solvent-consistency.md` |
| `point_A1/` | unknown medium and dispersion model (06/12) | `checks.solvent`, dispersion rows |
| `point_A3/` | chirality from the geometry (06/12) | `chiroptics` (known error 1.14 fixed) |
| `point_yaml_keys/` | unknown YAML keys (04/12) | `config/yaml_loader.py` |
| `step_12/` | options never read, removed (06/12) | `yaml_loader.LEGACY_KEYS` |
| `point_excepts/` | broad exceptions (06/12) | `parser_engine/scanlog.py`, `tests/test_broad_excepts.py` |
| `point_10.6/` | electron count (05/12) | `data_enrichment/electron_count.py` |
| `rdkit_vs_openbabel/` | RDKit instead of Open Babel (28/11) | `utility_services/molecule_graph.py` |
