# Zero transition density of O2 T3 (08/12/2026; investigation approved by Thomas Cauchy, raw logs read)

Scripts here: load.py, investigate.py, missing_amplitudes.py (grid 0.15 bohr, environment of the reports).

## Gaussian 09 (tests/data/gaussian/o2/TD.log)
- State 3 (6.61 eV, f = 0.0000, <S2> 2.006): 6B->9B -0.70903, 7B->8B +0.70903 in the log; cclib gives
  ((5,1),(8,1),-0.70903), ((6,1),(7,1),+0.70903) (0-based): identical.
- Beta MOs 5/6 = pi_x/pi_y, 7/8 = pi*_x/pi*_y (p weights 0.546 / 0.908 along one axis, 0 on the others).
- The products pi_x pi*_y and pi_y pi*_x are the same function on the grid (normalized overlap +1.000000):
  with opposite amplitudes they cancel, max |rho| = 4.2e-17 (T1, same two configurations with the same sign: 0.19).
- The pictures drew this numerical noise (former rule: noise cloud; rule T: "+/-1.04e-17, 18 %").

## ORCA 6.1 (tests/data/orca6/o2/TD.out, TDA)
- State 3 (6.96 eV): 5b->7b c = -0.70542825, 6b->8b c = -0.70542821 in the log; cclib identical. Sum of the
  squares printed 0.995258.
- Beta pi pair (MOs 5/6) and pi* pair (7/8) rotated around the axis by different angles (10.1 and 13.7 deg):
  in that basis the state also has the cross configurations 5b->8b and 6b->7b, below the printing threshold
  of ORCA, so not in the log.
- On the grid, max |rho| = 1.19e-2 with the printed amplitudes (the picture shows it at +/-0.0025, 48 %).
  Least-squares amplitudes of the two missing configurations: -0.04532 / +0.04532 (weights 0.0041 in all,
  close to the missing 0.0047; expected 0.705 sin(3.6 deg) = 0.044): with them max |rho| = 2.1e-8.
- Conclusion: not a cclib error nor a sign problem; an artefact of the amplitudes left out by ORCA (sum 0.995,
  above the 0.99 of the report's completeness warning, so no warning).

## Symmetry (Thomas Cauchy to confirm)
T1/T2 quasi-degenerate and T3 alone, as 3Delta_u and 3Sigma_u+; X3Sigma_g- x 3Sigma_u+ = Sigma_u-: no
real scalar function has Sigma- symmetry, so the transition density of T3 is zero, as Gaussian finds.

## Decisions (Thomas Cauchy, 08/12/2026)
- Symmetry confirmed: T3 = 3Sigma_u+, its transition density is zero.
- [presentation] a field whose largest absolute value is below 1e-6 (parameters.ZERO_FIELD) is drawn
  without surface, labelled "zero transition density", and the caption says why.
- ORCA amplitudes left out of the log: entry in docs/known_errors.md; the completeness threshold of the
  warning (0.99) is a later calibration point.

Scripts run from the repository root: `python studies/2026-12-08-zero-transition-density/investigate.py`.
