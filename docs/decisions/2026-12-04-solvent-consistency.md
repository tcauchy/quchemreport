# Log files computed in different media (solvent consistency)

- Date: 2026-12-04
- Status: accepted
- Kind: science (see CONTRIBUTING.md)
- Code: `config.QualityChecks.solvent`, `quality_check_engine.conformity.check_solvent`;
  choice of the ions of the CDFT indices and Fukui functions: `data_enrichment.reactivity.ion_single_point`
- Study: `tests/data/gaussian/h2co` and `tests/data/orca6/h2co` (`SP*_SMD`, `SP*_CPCM`); commit 8d5250f

## Problem

The conformity tests compared the program, formula, functional, basis set, geometry, charge
and multiplicity, but not the medium. A report could therefore combine a reference computed in
the gas phase with ions computed in a solvent, or the reverse. The ions of the conceptual DFT
indices (I, A, chi, eta, omega, DeltaN), condensed Fukui functions and Fukui grids were
chosen by their charge and geometry only. Only the model of the grids
(`conformity.select_reference_data`) already required the solvent of the reference. Reported
by the analysis of Codex (2026-12-02, point 2); not in `docs/known_errors.md`.

## Measurements

Formaldehyde, PBE0, at the ground-state optimized geometry (same coordinates and orientation
for all the logs): Gaussian 09 D.01 6-31G(d) with SMD water, ORCA 6.1 def2-SVP with CPCM
water. "Mixed" = gas-phase reference with the cation and anion in water. Values from the
current code (Slurm job 61647, `studies/2026-11-28-review/point_solvent/measure_solvent.py`).

| | Gaussian SMD | ORCA CPCM |
|---|---|---|
| I gas / water / mixed (eV) | 10.663 / 7.180 / 7.129 | 10.700 / 7.506 / 7.352 |
| A gas / water / mixed (eV) | −2.104 / 1.139 / 1.190 | −1.912 / 1.036 / 1.190 |
| eta water / mixed (eV) | 6.041 / 5.939 | 6.470 / 6.162 |
| condensed f+ (Mulliken) of O, gas / water / mixed | 0.276 / 0.273 / 0.362 | 0.261 / 0.242 / 0.302 |
| Fukui grids, integral of abs(mixed − water) | 0.18 e | 0.13 e |
| Fukui grids, integral of abs(water − gas), both consistent | 0.10 e | 0.06 to 0.09 e |

- The medium of the ions matters most (I and A change by about 3.5 eV between gas and
  water). The mixed I is shifted from the water value by the solvation energy of the
  neutral molecule (−0.051 eV SMD, −0.154 eV CPCM), the mixed A by its opposite; chi is
  unchanged and eta is off by twice the shift. (Sign of A corrected on 20/12/2026, Codex review:
  the sentence said that I and A move the same way; the table was right.)
- The condensed Fukui functions and the Fukui grids of a mixture contain the whole
  polarisation of the neutral density by the solvent. That error is larger than the solvent
  effect on the consistent Fukui functions.

## Options

1. Stop the program on mixed media, like a mixture of functionals.
2. A warning only. Mixed media are a common, valid practice: a geometry optimized in the gas
   phase and a TD-DFT in a solvent, for example.
3. A check that the user can switch off, enabled by default.

## Decision

Option 3, by Thomas Cauchy (2026-12-04): "it is up to the user to choose whether to accept the
merging of the results"; true by default. The check `quality_control.checks.solvent`:

- one medium: test OK;
- several media and `solvent: true` (default): the medium of each log is printed and the
  program stops, saying how to accept the mixture;
- several media and `solvent: false`: the medium of each log is printed with a warning, and
  the report is made.

Two media differ when the solvent name, the solvation model or the dielectric constant
(2 decimals) differ: water with SMD and water with IEFPCM give different energies.

For the CDFT indices and Fukui functions, when the mixture is accepted, an ion in the medium of
the reference is preferred; otherwise the other one is used with a warning (no block). The
ions must have the geometry and orientation of the reference (Thomas Cauchy: "not only the
same geometry but also the same orientation"): checked by the nuclear repulsion test, which
includes the single points, and by `same_geometry` for the Fukui grids (review finding 1.5).

## When to reconsider

- The medium is the one cclib reads (`scanlog.solvent_description`), checked with Gaussian 09
  and ORCA 6.1 only. Since 06/12/2026 (audit point A1) a log whose input asks for a solvent
  that cclib does not read has an unknown medium (warning, "unknown" in the report) instead of
  gas phase: measured with water, the Gaussian Onsager model (4.3 kcal/mol from the gas phase)
  and ORCA openCOSMO-RS were reported as gas phase before
  (`studies/2026-11-28-review/point_A1/FINDINGS.md`). The maintainer chose a warning,
  not a stop. To be confirmed for each other program before it is supported.
- Explicit solvent molecules and other environments (QM/MM, periodic) are not seen by this
  check.
- A solvent read with another name for the same medium (for example a user-defined solvent
  with the parameters of water) is taken as another medium.

## References

None: the measurements above are the evidence; the definitions of I, A and the Fukui
functions are those of `data_enrichment.conceptual_dft.CDFT_indices` and
`data_enrichment.conceptual_dft.fukui_function` (named `calc_orb.CDFT_Indices` and
`conceptual_dft.Fukui` on 04/12/2026).
