# 1.15 [science] (every nearest atom of an MEP extremum, within half a grid step): expected differences

Written 15/12/2026 before any check, against the snapshots of a5329c4.
- Every case with the MEP (all but h2co_nopictures if it has none): values gain "atoms" in each
  MEPExtremum; results.json "nearest_atom" (a number) becomes "nearest_atoms" (a list): hash change.
- o2_g09: the waist maximum (ring) "O (N°1)" becomes "O (N°1, 2)" in the MEP extrema table; atom stays 0, so
  direction, marker and pictures unchanged.
- o2_orca: the same row "O (N°2)" becomes "O (N°1, 2)"; atom 1 -> 0 (the lowest of the two), so its
  direction and the marker of the waist maximum move: the MEP picture(s) with markers change (and their
  hashes); values: atom, atoms, direction of that extremum.
- Other cases: atoms == [atom] unless an extremum lies within half a grid step (0.0375 bohr, about 2 pm)
  of being equidistant from two atoms; any such case is a difference to read one by one (not expected,
  not excluded: e.g. a minimum above the centre of a ring of hcfclbr/camphor/acetone is not such a case).
- Fast tests: + tests/test_mep_equidistant_atoms.py (3), test_open_shell ring assertion; updated
  test_export_json (nearest_atoms), test_mep_extremum_type (atoms).
