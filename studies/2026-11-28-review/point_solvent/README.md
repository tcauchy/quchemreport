# Solvent of the reference and of the ion single points (04/12/2026)

Point of the review of 28/11/2026, approved by Thomas Cauchy on 04/12/2026; decision record
`docs/decisions/2026-12-04-solvent-consistency.md`. Commits 8d5250f (test logs), 7c340a1 (`checks.solvent`),
6b71439 (`ion_single_point` prefers an ion in the medium of the reference).

## Methods
Formaldehyde, PBE0 (Gaussian 09 6-31G(d) SMD, ORCA 6.1 def2-SVP CPCM): neutral, cation and anion single points in water
at the geometry and orientation of the gas-phase optimization (`tests/data/gaussian/h2co`, `tests/data/orca6/h2co`;
`solvent_logs.slurm`). `measure_solvent.py` computes the CDFT indices and Fukui functions with the reference and the
ions in the same or in different media; `ion_choice.py` shows which ion the code of 7c340a1 picks when several are
given.

## Results
- Reference in the gas phase, ions in water: I is shifted from the water value by the solvation energy of the
  neutral (-0.051 eV Gaussian, -0.154 eV ORCA) and A by its opposite; the electronegativity is unchanged, the
  hardness is off by twice that shift (Gaussian 6.041 -> 5.939 eV, ORCA 6.470 -> 6.162 eV); condensed Mulliken f+ on O off by up to 0.09 e; the Fukui grids differ by the polarisation density of
  the neutral (integral of |difference| 0.18 / 0.13 e, more than water against gas phase, 0.06-0.10 e).
- Before 6b71439, with the check off, the ion used was the first of the YAML file: I = 7.129 or 10.663 eV
  (Gaussian), 7.352 or 10.700 eV (ORCA) for the same files (`ion_choice_7c340a1.txt`).

Paths in the scripts are those of the maintainer's cluster.

Corrected on 20/12/2026 (Codex review of bd37eab, finding B2): the first result said that I and A move the same way
and that the hardness is off by a factor 2, and the methods gave one basis for both programs.
