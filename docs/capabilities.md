# Capabilities and limits

What QuChemReport does today (version of 08/12/2026), and what it does not do or does only
approximately. For how to prepare the calculations and the content of each section of the report,
see the [manual](manual/manual.md); for what is planned, [roadmap.md](roadmap.md).

## What it reads

- **Programs**: Gaussian (09 and 16) and ORCA (5, 6 and 7), through cclib. Tested on real
  calculations with Gaussian 09 D.01, ORCA 6.1 and ORCA 7.0 (ORCA 5: one frozen test output;
  Gaussian 16: only through cclib's own tests). The other programs that cclib reads (ADF, Dalton, GAMESS,
  Molpro, NWChem, Psi4, Q-Chem, Turbomole...) are accepted but not tested: the computational
  details of the report say so.
- **Calculations on one molecule (one conformer)**: ground-state optimization and frequencies,
  single points of the cation and anion, vertical excited states (TD-DFT, TDA, singlets and
  triplets), optimized excited states (S1, T1), several steps in one file (`--Link1--`,
  compound ORCA jobs).
- **Wavefunctions**: restricted and unrestricted (open-shell references such as triplet O2),
  spherical and Cartesian basis functions up to g, mixed 6D/7F basis sets, effective core
  potentials, implicit solvent (PCM, SMD, CPCM).

## What it checks

The log files must describe the same molecule at the same level of theory: same atoms and
topology, same conformer (nuclear repulsion energy, then superposition: an enantiomer stops),
consistent charges and multiplicities, same functional with the same dispersion correction (or the same
method for logs without a functional: HF, MP2, CCSD(T)), same
basis set (number of basis functions, printed basis set, and its name when a log does not print it) and
solvent. A log of the same conformer whose atoms are listed in another order is put
in the order of the reference (bonds matched with RDKit), with a note. The report stops with
a message when they do not. It warns about optimizations that did not converge, imaginary
frequencies, spin contamination (`<S^2>` more than 0.1 from S(S+1): ions, open-shell references and their excited
states), incomplete excitation amplitudes, and excited-state densities
that are only approximate.

## What it reports

- **Molecule and calculations**: picture with atom numbers, formula, mass, InChI, SMILES; table
  of the log files; computational details (method, functional and dispersion, basis set,
  integration grid, RI approximation and auxiliary basis sets, solvent, convergence).
- **Wavefunction**: energies, frontier and requested orbitals, molecular electrostatic potential
  on the van der Waals surface with its minima and maxima, Mulliken, Hirshfeld and CM5 charges.
- **Frequencies**: thermochemistry and intense IR vibrations.
- **Reactivity**: conceptual DFT indices, condensed and 3D Fukui functions, dual descriptor.
- **Excited states**: table of the selected states (energies, oscillator and rotatory strengths in
  the length and velocity gauges, charge-transfer indices Lambda, d_CT, q_CT, main excitations);
  absorption and CD spectra (CD only for a chiral geometry: decided from the geometry, not from
  the rotatory strengths, which are noisy for achiral molecules with ORCA); unrelaxed electron density differences
  (attachment - detachment, complete expression of Furche and Ahlrichs 2002, eq. 19, from the printed
  amplitudes; the relaxation of the orbitals is not included: beyond about 4-5 Angstrom of d_CT the
  relaxed density can give a markedly different value, Maschietto et al. 2018); natural transition orbitals; transition densities with the electric
  and magnetic transition dipoles drawn to scale, and the dissymmetry factor g.
- **Optimized excited states**: adiabatic and 0-0 energies, vertical absorption and emission, Stokes shift,
  adiabatic S1-T1 energy, fluorescence rate and radiative lifetime; emission and CPL spectra, density difference of the emission.
- **Spin-orbit coupling (ORCA `dosoc`)**: coupling matrix elements, Jablonski-Perrin diagram,
  phosphorescence (radiative rates and lifetime of the T1 sublevels).
- **Coordinates** of every distinct geometry, in pm.

## Pictures and output

- 3D pictures rendered off screen with VTK (Mayavi), or with POV-Ray (soft shadows, ambient
  occlusion); one or two views chosen from the shape of the molecule, the same for all the
  geometries of a molecule; a second view when a dipole arrow points at the viewer.
- Spectra with the main axis in cm-1, eV or nm, and another unit (or none) on the top axis.
- Report in PDF (LaTeX), in two layouts (`output.layout`): `full` (title page, headers) or
  `minimal` (plain, easy to convert to a word processor for supporting information); the content
  is chosen part by part (`output.include`). The pictures are kept as PNG files for talks and papers.
- A folder that already holds a report is not overwritten unless asked (`output.if_exists`).

## Limits

### Inputs

- Only Gaussian and ORCA are tested. The other programs read by cclib are accepted (`program`
  in the YAML file), without any test of what QuChemReport does with their logs (splitting of
  multi-step files, amplitudes, populations): check their reports against the logs.
- One molecule, one conformer per report: no Boltzmann average of conformers, no comparison of
  several molecules.
- The pictures are rebuilt from the basis set and the molecular orbitals: they must be printed
  (Gaussian `pop=full gfprint`; ORCA `Print[ P_Basis ] 2` and `Print[ P_MOs ] 1`). The density differences,
  transition densities, NTO, Lambda, d_CT and q_CT of a TD need the orbitals of the TD itself (manual, section 2).
- cclib: the release 1.8.1 cannot read ORCA 6 outputs; use its development version. Several cclib
  changes made for QuChemReport are not merged yet (effective core potentials, dispersion model,
  de-excitation amplitudes, ORCA transition and magnetic dipoles); without them some outputs are
  missing or approximate, see the table in the [README](../README.md#requirements). The
  installation of the laboratory has all of them.

### Excited states

- The programs print by default only the main excitation amplitudes (|X| > 0.1, no de-excitation
  amplitudes Y): density differences, NTO and transition densities are then approximate (the
  report says so). Gaussian `IOp(9/40=4)` or ORCA `tprint 1e-8` print all of them. With
  `IOp(9/40=3)` or `tprint 1e-6` (|c| > 1e-3) the density differences, Lambda, d_CT and NTO are exact,
  the transition densities not yet (up to 25 % off; studies/2026-12-14-full-tddft-printing-cutoff).
- With the default printing, a state can even be drawn with a density it does not have: when the orbitals of a
  degenerate pair (linear or highly symmetric molecules) are rotated differently in the occupied and virtual
  sets, the missing amplitudes are the ones that cancel a transition density that is zero by symmetry (O2 ORCA
  6.1, T3: a residual of 5 % of the other states, sum of the printed squares 0.995;
  studies/2026-12-08-zero-transition-density). The report marks these pictures approximate from the printing
  cutoff of the log (since 14/12/2026), whatever that sum; with tprint 1e-6 the residual is gone
  (studies/2026-12-08-amplitude-completeness, finding 4).
  Listed as known error AMP1 until 15/12/2026, when it was no longer silent.
- ORCA without TDA (`tda false`) prints only the weights of the excitations: no transition density
  for these states. With TDA (ORCA's default), the rotatory strengths of the length and velocity
  gauges can differ strongly, even in sign (marked "sign uncertain").
- The magnetic transition dipole and R(length) depend on the origin of the program;
  R(velocity) does not.
- Spin-orbit couplings and phosphorescence: ORCA only (Gaussian does not compute them).
- Open-shell references: TD-DFT gives only the states with the spin projection of the reference
  (no spin-flip; singlet O2 is not among the states of triplet O2).
- Emission: one optimized excited state per optimization; no vibronic structure, no Kasha
  analysis between several optimized states.
- Choice of the states drawn (`selection.mode: relevant`, the default): the three lowest states
  of each multiplicity, the states that make the bands of the spectra, the triplets coupled to S1
  with spin-orbit couplings, and those given in `selection.states`, at most 15, each with its reason
  ([manual, section 5.6](manual/manual.md#56-excited-states)); the share of the bands and the cap were calibrated on four molecules
  only (acetone, CHFClBr, a dye and [6]helicene).

### Spectra

- Gaussian bands of one width for all the states (`output.spectrum_fwhm`, 3000 cm-1 by default), no vibronic structure, no
  solvent broadening beyond the computed energies.
- The highest computed states are only a part of the spectrum: the region above the last computed
  state is unknown.

### Electrostatic potential and reactivity

- MEP: memory grows quickly with the size of the molecule (the grid and a Fourier transform);
  run large molecules on a node with enough memory, or disable `MEP_maps`. Effective core
  potentials need the cclib change for the core electrons.
- Fukui functions need the single points of the cation and anion with their orbitals, at the
  geometry of the reference.

### Practical

- Rendering is done in software (Xvfb, Mesa): the 3D pictures take most of the run time (full
  report of acetone with its excited states: about 3 minutes with VTK, 11 with POV-Ray; much
  more for large molecules).
- The report is in English only.
