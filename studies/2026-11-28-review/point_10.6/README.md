# Electron count (05/12/2026)

Step 10.6 of the review of 28/11/2026, approved by Thomas Cauchy. Measured first (`core_none.py`, result
`core_none_33c4971.txt`): over the 113 logs of `tests/data`, `core_electrons_per_atoms` is never None, so the
branch for None never runs. Then abae583 [refactor], a pure move of the electron count to
`data_enrichment/electron_count.py` (`out/` holds the moved code, `verify_move.txt` the check that the functions are
unchanged), and da4995d [refactor], the occupations use `valence_electrons`.
