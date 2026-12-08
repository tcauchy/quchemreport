# Development plan

What is planned, roughly in order, with its state. Decisions are taken by Thomas Cauchy; the
reasons of the choices already made are written in the code where they apply. What QuChemReport
does today is in [capabilities.md](capabilities.md).

Last update: 08/12/2026.

## Next (order of the audit synthesis of 06/12/2026, approved by Thomas Cauchy)

1. **Reproducible installation** (audit C1): a pinned environment (exact versions, cclib at an
   identified commit), an installation checked on a clean machine, a runnable example; then
   portable numerical references and a minimal continuous integration (C2).
2. **Typed results, export and status per result** (E2, then B2 and B3), then the computations out
   of the pictures and the report with a manifest of the pictures, the memory of the grids and a
   restart (E1, E3).
3. **Documentation**: history out of the code and the user pages (D2), a report guide per quantity
   with a glossary (D4), tutorials (D5).
4. **ORCA full TD-DFT** (tda false): its X and Y amplitudes, once ORCA 7.0 and cclib give them
   (density differences, transition densities and NTO, today available with TDA only).
5. **Figures sharing one caption** (idea of Thomas Cauchy, 08/12/2026): not decided.

## cclib (external)

6. **Pull requests**, to follow up:
   - #1972 core electrons with effective core potentials, and #1973 dispersion model: open,
     waiting for the maintainers;
   - XYZ writer of Gaussian optimizations (branch `xyz-writer-comments`, pushed to the fork):
     to open; QuChemReport no longer needs it (RDKit takes the coordinates directly since
     28/11/2026), but other users of cclib do;
   - ORCA transition dipoles, Gaussian de-excitation amplitudes, ORCA negative RPA weights, ORCA
     velocity and magnetic transition dipoles: prepared, to open after the answers on #1972 and
     #1973 (the last two add the same new test file and will need a rebase).
7. **ORCA functional**: let cclib expose the definition of the functional printed by ORCA
   (exchange, correlation, share of exact exchange), so that QuChemReport no longer reads it
   from the log itself.
8. **Spin-orbit couplings**: propose a format for them to cclib (issue #1419), and move the ORCA
   reader of QuChemReport there.

## Report

9. **Summary at the top of the report** (key numbers of the molecule and its excited states).
10. **Jablonski diagram**: relaxed states (optimized S1 and T1) and radiative arrows.
11. **Height of the picture grids** adapted to the length of their caption (a grid is now cut
   after 190 mm of pictures even when the page could hold it with its caption).

## Calculations

12. **Condensed Fukui functions and density differences per atomic basin** (Becke, Hirshfeld,
   Bader), with the grids and gradients of QMCkl. Studied on 27/11/2026 (prototype on the grid of
   QuChemReport: Voronoi, Becke, Hirshfeld with computed free atoms, Bader by steepest ascent):
   the Hirshfeld values match those printed by Gaussian and ORCA within 0.01; condensed Fukui
   functions do not depend on the grid step (0.25 to 0.10 bohr) and take about a second;
   condensed density differences give the charge moved per atom and fragment. Absolute charges
   would need the core treatment of the MEP. Decision pending.
13. **MEP on the molecular surface only**: studied on 24/11/2026, no gain worth it today;
    to reconsider together with the atomic grids of point 9 (it would save the memory of the
    Fourier transform for large molecules).
14. **TREXIO export** of the wavefunction (optional).

## Tests on real calculations

15. Cases still to cover: Gaussian triplet emission, ORCA emission end to end, range-separated
    and double-hybrid functionals with ORCA, Gaussian 16 outputs.

## Options removed until they are implemented

Removed from the YAML file on 06/12/2026 because they were validated but never read (older files
keep them without a warning):

16. **Strict or lax comparison of the methods** (`quality_control.method_consistency`).
17. **Other report formats**: HTML or Markdown besides PDF (`output.format`).
18. **Memory limit** of the grid computations (`resources.memory`).

## Done recently

- 06-08/12/2026 (audits and review, approved point by point): unknown solvent and dispersion
  shown as unknown (A1); conformer check by superposition with a proper rotation (A2); chirality
  decided from the geometry (A3); provenance block (B1); names and clean-ups (E4); iso-values of
  the 3D pictures bounded by the enclosed share (rule T); a zero transition density drawn as such;
  printing cutoff of the excitation amplitudes in the computational details (completeness
  threshold kept at 0.99 after measurement); Lambda over every printed pair; NTO from X + Y;
  global conceptual DFT indices from the energies alone; conventions and references (with DOI) in
  the report; bibliography `docs/references.md`; CONTRIBUTING.md approved.
- 28/11-04/12/2026: review steps 1 to 12 (post-SCF energies, excited-state frequencies, solvent
  check, pdflatex errors, split of the large modules, names of the pictures, duplicates, errors and
  messages); Open Babel replaced by RDKit.
- 27/11/2026: selection of the relevant excited states (tables and pictures); equivalent MEP
  extrema grouped by topological prominence.

- 27/11/2026: transition densities and dipoles (electric and magnetic, to scale), rotatory
  strengths in both gauges and dissymmetry factor; complete (unrelaxed) density differences; arrows of constant
  thickness and second view along the line of sight; spectrum axes in cm-1, eV or nm with dark
  states shown; no CD for achiral molecules; no silent overwrite of a previous report; works with
  the cclib development version (crash of its XYZ writer avoided).
- 26/11/2026: report layout, open-shell references, configurable colours, POV-Ray rendering.
- 24/11/2026: MEP extrema, automatic camera views, spin-orbit coupling and phosphorescence (ORCA).
