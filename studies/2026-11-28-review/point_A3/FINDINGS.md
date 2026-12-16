# Point A3 (Claude audit S3): chirality decided from the geometry — measurements 06/12/2026

Today: chiroptics.is_chiral(R) = max|R| > CHIRAL_ROTATORY_STRENGTH (1e-3, 1e-40 cgs), called in 4 places: magnetic
dipoles + dissymmetry of the transition dipoles (data_enrichment/excited_states.py:341,
optimized_excited_states.py:229), CD / CPL drawn (visualization_engine/generate_visualization.py:382, 560), and the
"No CD spectrum" sentence (report_generator/excited_states.py:94). Intended behaviour (known error 1.14): a CD/CPL
asked for is drawn for a chiral molecule, including an achiral compound in a chiral conformation; the error is the
R threshold, which ORCA's noise exceeds.

Measure (measure_chirality.py / .txt): RMSD between a geometry and its mirror image after superposition, minimized
over the numberings that keep the bond graph (RDKit automorphisms); small = superimposable = achiral.
- Achiral, optimized: h2co, o2, hcn, ch3i 0 to 2e-16 A; acetone g09 2e-6 A; phenanthrene 2.9e-4 A;
  acetone ORCA 6.1 (no symmetry used): OPT_FREQ / TD 5.6e-3 A (max|R| 0.40), OPT_ES1 3.0e-4 A (max|R| 4.19!),
  OPT_ET1 2.9e-3 A (0.95), acetone CPCM ORCA 5.4e-3 A.  -> R noise of ORCA up to 4.2 for a geometry achiral
  within 3e-4 A: known error 1.14, measured.
- Weakly chiral: dye07 (45 atoms, = tests/data/geometries/mol07) 3.5e-2 A with max|R| 7.1 from GAUSSIAN (noise of
  Gaussian for achiral molecules ~4e-4): a genuinely chiral (twisted) conformation, to keep chiral.
- Chiral: HCFClBr 1.23 A; [6]helicene 2.35 A; mol01-mol10 1.8 to 11.8 A; butanediol conformers 1.4 A.
-> a threshold between 5.6e-3 A (largest noise, ORCA) and 3.5e-2 A (weakest chiral case) separates every case.

Performance: enumerating the automorphisms explodes for symmetric molecules: mol03 (85 atoms) and mol10 (408 atoms)
reach the cap of 100000 numberings in 17 s and 30 s, with no guarantee of the minimum. The same enumeration is in
atom_order.atom_permutation (0dda859, only used when the atom order differs: worst case a false "could not be
matched" stop after ~30 s, never a wrong reordering).

## Biphenyl (Thomas's request): chiral conformation of an achiral compound — job 61866, biphenyl_analysis.py/.txt
g09 D.01 PBE0/6-31G(d), logs in biphenyl/gaussian/biphenyl.
- Twisted minimum (no imaginary frequency): torsion 38.8 deg, distance to its mirror image 1.00 A: geometrically
  chiral. TD: R = -48.4, 1.3, 0.1, 156.8, -82.2 ... (larger than HCFClBr, 33.8): a real CD of this conformer.
- Planar (torsion frozen at 0, 1 imaginary frequency): distance to the mirror image 8.4e-4 A, yet R up to 0.166
  (Gaussian): far above the R threshold 1e-3 and the "~4e-4" noise assumed for Gaussian. The small R follows the
  small residual distortion (R ~ 150 for 1 A): today's criterion would draw a CD for planar biphenyl; the geometric
  one (threshold 0.01-0.015 A) does not.
- Perpendicular (frozen at 90, 1 imaginary frequency): distance 9.9e-5 A.
- Torsion barriers from the minimum: planar dE 2.26 kcal/mol (dG298 3.06), perpendicular dE 2.59 (dG298 2.93): the
  two enantiomeric conformations interconvert in far less than a nanosecond at room temperature (kT/h exp(-dG/RT)
  ~ 4e10 s-1 for 3 kcal/mol): biphenyl is racemic in solution and shows no CD, although each conformer has one.
-> Neither the R threshold nor the geometry of ONE conformer can tell conformational from configurational chirality:
   it depends on the barrier between the enantiomeric forms, which one report does not compute.
