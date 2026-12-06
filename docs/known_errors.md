# Known errors

Errors found in QuChemReport and not fixed yet. `[refactor]` changes (see `CONTRIBUTING.md`)
reproduce them exactly; each one is fixed by its own `[science]` change, after the maintainer's approval, and then
removed from this list (with the commit that fixed it).

Source: full review of 2026-11-28 (findings 1.x). File:line refer to commit 08f9220.

| # | Error | Where | Evidence | Reports affected |
|---|---|---|---|---|
| 1.15 | MEP extrema of a linear molecule depend on floating-point ties: on the ring around the axis every vertex has the same value, so whether one of them is taken as a strict local maximum (or minimum), and which atom is the nearest to a waist extremum, depends on the last bits of the coordinates | `mep_surface.py` (surface extrema and their grouping) | O2 ORCA (snapshot `o2_orca`): the ring maximum at the O–O waist (+8.0 kcal/mol) is missed before step 3b and found after it (46315dd), for a change of the coordinates of 7e-10 (relative); with Gaussian (`o2_g09`) it is found (+5.7 kcal/mol, nearest atom N°1 instead of N°2) (`validation/revue_complete_20261128/references/jobs/detail_3b-60383.out`) | linear molecules (MEP extrema table and picture) |
| OB1 | A set of logs including an ion of charge ±3 or more stops with "too many different formulas": the charge signs are removed by counting the digits of the charge (written for `+2`), but the formula carries one sign per unit (`+++`) | `conformity.py:150-170` (`formulas_nocharges`) | charge 3: `C3H6O+++` cleaned to `C3H6O+`, not `C3H6O` (found 28/11/2026 while replacing Open Babel; signs checked for charges −2 to +3) | none of the reference reports; any set with a trication or trianion |
