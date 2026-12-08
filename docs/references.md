# Bibliography

The papers, reports and programs behind the methods of QuChemReport, with the code that uses
them. A method taken from the literature also cites its paper in the docstring of the function
that implements it (CONTRIBUTING.md section 3.4).

Status of each entry:

- **DOI checked**: the DOI leads to this paper (title, journal, volume, pages and authors read in
  the Crossref or DataCite record, 08/12/2026);
- **equation checked against <source>**: the code was compared with the paper;
- **to be confirmed**: not checked yet. Never write a reference that was not checked; ask the
  maintainer, who can provide the paper.

## Excited states

- M. J. G. Peach, P. Benfield, T. Helgaker, D. J. Tozer, "Excitation energies in density functional
  theory: An evaluation and a diagnostic test", *J. Chem. Phys.* **2008**, 128, 044118.
  DOI [10.1063/1.2831900](https://doi.org/10.1063/1.2831900). DOI checked; equations 2-4 checked
  (08/12/2026): every printed pair, k = X + Y (X alone in TDA). Used for: the Lambda index (overlap
  of the occupied and virtual orbitals), `transition_densities.lambda_indices`.
- T. Le Bahers, C. Adamo, I. Ciofini, "A Qualitative Index of Spatial Extent in Charge-Transfer
  Excitations", *J. Chem. Theory Comput.* **2011**, 7, 2498-2506.
  DOI [10.1021/ct200308m](https://doi.org/10.1021/ct200308m). DOI checked; equation to be confirmed.
  Used for: d_CT, q_CT and mu_CT from the density difference, `transition_densities.ES_densities`.
- M. Head-Gordon, A. M. Grana, D. Maurice, C. A. White, "Analysis of Electronic Transitions as the
  Difference of Electron Attachment and Detachment Densities", *J. Phys. Chem.* **1995**, 99,
  14261-14270. DOI [10.1021/j100039a012](https://doi.org/10.1021/j100039a012). DOI checked; equation
  to be confirmed (the formula of the code was compared with the density from all the amplitudes of
  Gaussian, IOp(9/40=4), on acetone and HCFClBr, 27/11/2026: `transition_densities.difference_density`).
  Used for: the unrelaxed density difference,
  attachment minus detachment, `transition_densities.attachment_detachment`.
- R. L. Martin, "Natural transition orbitals", *J. Chem. Phys.* **2003**, 118, 4775-4777.
  DOI [10.1063/1.1558471](https://doi.org/10.1063/1.1558471). DOI checked; eqs. 1-8 checked
  (08/12/2026): CIS/TDA, the matrix X. Used for: the NTO (singular value decomposition of the
  amplitudes), `nto.build_nto_pairs`, `transition_densities.transition_orbital_pairs`.
- F. Plasser, M. Wormit, A. Dreuw, "New tools for the systematic analysis and visualization of
  electronic excitations. I. Formalism", *J. Chem. Phys.* **2014**, 141, 024106.
  DOI [10.1063/1.4885819](https://doi.org/10.1063/1.4885819). DOI checked; eq. 53 checked
  (08/12/2026): NTO = SVD of the transition density matrix, any method (X + Y in full TD-DFT). Used
  for: `nto.build_nto_pairs` (X + Y since 08/12/2026), `transition_densities.transition_orbital_pairs`.
- S. J. Strickler, R. A. Berg, "Relationship between Absorption Intensity and Fluorescence Lifetime
  of Molecules", *J. Chem. Phys.* **1962**, 37, 814-822.
  DOI [10.1063/1.1733166](https://doi.org/10.1063/1.1733166). DOI checked; the factor
  8 pi^2 e^2 / (me c) checked against CODATA 2022 (units.py, 29/11/2026); the relation as used (narrow
  band, refractive index 1) to be confirmed. Used for: the radiative rates of the optimized excited
  states, `units.RADIATIVE_RATE_PER_F_CM1_SQUARED`, `optimized_excited_states`.

## Spectra

- P. J. Stephens, N. Harada, "ECD cotton effect approximated by the Gaussian curve and other
  methods", *Chirality* **2010**, 22, 229-233 (online 2009).
  DOI [10.1002/chir.20733](https://doi.org/10.1002/chir.20733). DOI checked; equations 1, 2 and 4-6
  checked: the CD bands were rewritten from them on 29/11/2026 (`spectra.CD_heights`; constant
  `units.R_PER_CD_AREA` from their eq. 1a). Used for: CD and CPL spectra.
- Gaussian, Inc., "Creating UV/Visible Plots from the Results of Excited States Calculations",
  technical note, https://gaussian.com/uvvisplot/ (updated 21/06/2017). No DOI; equations 1-5 checked:
  the absorption bands were rewritten from them on 29/11/2026 (`spectra.absorption_heights`).
  Used for: absorption, emission and phosphorescence spectra.

## Conceptual DFT and charges

- R. G. Parr, W. Yang, "Density functional approach to the frontier-electron theory of chemical
  reactivity", *J. Am. Chem. Soc.* **1984**, 106, 4049-4050.
  DOI [10.1021/ja00326a036](https://doi.org/10.1021/ja00326a036). DOI checked. Used for: the Fukui
  functions f+ and f- (finite differences of the densities of the ions),
  `conceptual_dft.fukui_function`.
- C. Morell, A. Grand, A. Toro-Labbé, "New Dual Descriptor for Chemical Reactivity", *J. Phys.
  Chem. A* **2005**, 109, 205-212. DOI [10.1021/jp046577a](https://doi.org/10.1021/jp046577a).
  DOI checked; equation to be confirmed. Used for: the dual descriptor f+ - f-, on the grid and
  condensed, `conceptual_dft`.
- R. G. Parr, R. G. Pearson, "Absolute hardness: companion parameter to absolute
  electronegativity", *J. Am. Chem. Soc.* **1983**, 105, 7512-7516.
  DOI [10.1021/ja00364a005](https://doi.org/10.1021/ja00364a005). DOI checked. Used for: the hardness;
  the code uses Eta = I - A (`conceptual_dft`, global indices): the factor 1/2 of each paper's
  definition is to be confirmed (audit point A4 b).
- R. G. Parr, L. v. Szentpály, S. Liu, "Electrophilicity Index", *J. Am. Chem. Soc.* **1999**, 121,
  1922-1924. DOI [10.1021/ja983494x](https://doi.org/10.1021/ja983494x). DOI checked; the convention
  of the code (Omega = Chi^2 / (2 Eta), DeltaN = Chi / Eta with Eta = I - A) against the paper to be
  confirmed (audit point A4 b). Used for: Omega and DeltaN, `conceptual_dft`.
- P. Geerlings, F. De Proft, W. Langenaeker, "Conceptual Density Functional Theory", *Chem. Rev.*
  **2003**, 103, 1793-1874. DOI [10.1021/cr990029p](https://doi.org/10.1021/cr990029p). DOI checked.
  General review of the quantities above; not cited in the code.
- F. L. Hirshfeld, "Bonded-atom fragments for describing molecular charge densities", *Theor. Chim.
  Acta* **1977**, 44, 129-138. DOI [10.1007/BF00549096](https://doi.org/10.1007/BF00549096). DOI
  checked. Used for: the Hirshfeld charges read in the logs (computed by the program), the condensed
  Fukui functions.
- A. V. Marenich, S. V. Jerome, C. J. Cramer, D. G. Truhlar, "Charge Model 5: An Extension of
  Hirshfeld Population Analysis for the Accurate Description of Molecular Interactions in Gaseous
  and Condensed Phases", *J. Chem. Theory Comput.* **2012**, 8, 527-541.
  DOI [10.1021/ct200866d](https://doi.org/10.1021/ct200866d). DOI checked. Used for: the CM5 charges
  read in the Gaussian logs.
- R. S. Mulliken, "Electronic Population Analysis on LCAO-MO Molecular Wave Functions. I", *J. Chem.
  Phys.* **1955**, 23, 1833-1840. DOI [10.1063/1.1740588](https://doi.org/10.1063/1.1740588). DOI
  checked. Used for: the Mulliken charges read in the logs, the condensed Fukui functions.

## Electrostatic potential

- R. F. W. Bader, M. T. Carroll, J. R. Cheeseman, C. Chang, "Properties of atoms in molecules: atomic
  volumes", *J. Am. Chem. Soc.* **1987**, 109, 7968-7979.
  DOI [10.1021/ja00260a006](https://doi.org/10.1021/ja00260a006). DOI checked; that it is the paper
  behind the 0.001 e/bohr^3 surface named "Bader's van der Waals surface" in the code is to be
  confirmed. Used for: the surface of the MEP map, `mep_surface`.
- J. S. Murray, P. Politzer, "The electrostatic potential: an overview", *WIREs Comput. Mol. Sci.*
  **2011**, 1, 153-163. DOI [10.1002/wcms.19](https://doi.org/10.1002/wcms.19). DOI checked; the code
  names Murray and Politzer without a paper: which of their papers it meant is to be confirmed.
  Used for: the convention of the 0.001 e/bohr^3 surface, `mep_surface`.
- T. Lu, F. Chen, "Multiwfn: A multifunctional wavefunction analyzer", *J. Comput. Chem.* **2012**, 33,
  580-592. DOI [10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885). DOI checked. The program named
  in the comments of `mep_surface` and `visualization_engine.wavefunction` for the convention of the
  surface.

## Geometry

- W. Kabsch, "A solution for the best rotation to relate two sets of vectors", *Acta Cryst. A*
  **1976**, 32, 922-923. DOI [10.1107/S0567739476001873](https://doi.org/10.1107/S0567739476001873).
  DOI checked. Used for: the superposition of the geometries (conformer check, audit point A2;
  orientation of the pictures), `utility_services.geometry.kabsch_rotation`, `atom_order`,
  `scene_3d`.

## Constants

- P. J. Mohr, D. B. Newell, B. N. Taylor, E. Tiesinga, "CODATA recommended values of the fundamental
  physical constants: 2022", *Rev. Mod. Phys.* **2025**, 97, 025002.
  DOI [10.1103/RevModPhys.97.025002](https://doi.org/10.1103/RevModPhys.97.025002). DOI checked; values
  checked (units.py). Used for: every constant and unit conversion, `utility_services/units.py`.
- E. Tiesinga, P. J. Mohr, D. B. Newell, B. N. Taylor, "CODATA recommended values of the fundamental
  physical constants: 2018", *Rev. Mod. Phys.* **2021**, 93, 025010.
  DOI [10.1103/RevModPhys.93.025010](https://doi.org/10.1103/RevModPhys.93.025010). DOI checked. The set
  used until the change to CODATA 2022 (comments of `spectra` and `units`).

## Colours

- G. M. Machado, M. M. Oliveira, L. A. F. Fernandes, "A Physiologically-based Model for Simulation of
  Color Vision Deficiency", *IEEE Trans. Vis. Comput. Graph.* **2009**, 15, 1291-1298.
  DOI [10.1109/TVCG.2009.113](https://doi.org/10.1109/TVCG.2009.113). DOI checked. Used for: the
  colour-blind check of the surface colours, `utility_services.parameters` (26/11/2026).
- F. Crameri, G. E. Shephard, P. J. Heron, "The misuse of colour in science communication", *Nat.
  Commun.* **2020**, 11, 5444. DOI [10.1038/s41467-020-19160-7](https://doi.org/10.1038/s41467-020-19160-7).
  DOI checked; and F. Crameri, "Scientific colour maps", Zenodo,
  DOI [10.5281/zenodo.1243862](https://doi.org/10.5281/zenodo.1243862) (all versions; DOI checked in
  DataCite). Used for: the blue-grey of the oleron map, `utility_services.parameters`.

## Programs and libraries

- N. M. O'Boyle, A. L. Tenderholt, K. M. Langner, "cclib: A library for package-independent
  computational chemistry algorithms", *J. Comput. Chem.* **2008**, 29, 839-845.
  DOI [10.1002/jcc.20823](https://doi.org/10.1002/jcc.20823). DOI checked. cclib reads every log; the
  comment of `spectra` cites this paper for GaussSum, from which the spectra were adapted until
  29/11/2026.
- E. Berquist et al., "cclib 2.0: An updated architecture for interoperable computational chemistry",
  *J. Chem. Phys.* **2024**, 161, 042501. DOI [10.1063/5.0216778](https://doi.org/10.1063/5.0216778).
  DOI checked. The current architecture of cclib.
- E. Posenitskiy et al., "TREXIO: A file format and library for quantum chemistry", *J. Chem. Phys.*
  **2023**, 158, 174801. DOI [10.1063/5.0148161](https://doi.org/10.1063/5.0148161). DOI checked.
  Used for: the wave function passed to QMCkl, `qmckl_backend`.
- E. Slootman et al., "QMCkl: A kernel library for quantum Monte Carlo applications", *J. Chem.
  Phys.* **2026**, 164, 112501. DOI [10.1063/5.0316155](https://doi.org/10.1063/5.0316155). DOI
  checked. Used for: the orbitals and densities on the grids, `qmckl_backend`.
- P. Ramachandran, G. Varoquaux, "Mayavi: 3D Visualization of Scientific Data", *Comput. Sci. Eng.*
  **2011**, 13, 40-51. DOI [10.1109/MCSE.2011.35](https://doi.org/10.1109/MCSE.2011.35). DOI checked.
  Used for: the 3D pictures (VTK), `visualization_engine`.
- RDKit: Open-source cheminformatics, https://www.rdkit.org, Zenodo
  DOI [10.5281/zenodo.591637](https://doi.org/10.5281/zenodo.591637) (all versions; DOI checked in
  DataCite). Used for: the bonds, the symmetry classes of the atoms and the identifiers (InChI,
  SMILES), `utility_services.molecule_graph`.
- VTK (https://vtk.org) and POV-Ray (https://www.povray.org): rendering of the pictures. No paper
  cited.
