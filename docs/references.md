# Bibliography

The papers, reports and programs behind the methods of QuChemReport, with the code that uses
them. A method taken from the literature also cites its paper in the docstring of the function
that implements it (CONTRIBUTING.md section 3.4). BibTeX of the same entries: [references.bib](references.bib).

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
- J. Moore, H. Sun, N. Govind, K. Kowalski, J. Autschbach, "Charge-Transfer Versus Charge-Transfer-Like
  Excitations Revisited", *J. Chem. Theory Comput.* **2015**, 11, 3305-3320.
  DOI [10.1021/acs.jctc.5b00335](https://doi.org/10.1021/acs.jctc.5b00335). DOI checked. Limits of Lambda
  as a charge-transfer diagnostic.
- F. Maschietto, M. Campetella, M. J. Frisch, G. Scalmani, C. Adamo, I. Ciofini, "How are the charge
  transfer descriptors affected by the quality of the underpinning electronic density?", *J. Comput.
  Chem.* **2018**, 39, 735-742. DOI [10.1002/jcc.25144](https://doi.org/10.1002/jcc.25144). DOI checked;
  read: unrelaxed and relaxed d_CT agree qualitatively, quantitatively only up to about 4-5 Angstrom
  (cited in the report).
- T. Le Bahers, C. Adamo, I. Ciofini, "A Qualitative Index of Spatial Extent in Charge-Transfer
  Excitations", *J. Chem. Theory Comput.* **2011**, 7, 2498-2506.
  DOI [10.1021/ct200308m](https://doi.org/10.1021/ct200308m). DOI checked; eqs. 2-7 checked
  (08/12/2026); the paper does not say whether its TD-DFT densities are relaxed, the code uses the
  unrelaxed one (Furche and Ahlrichs 2002 below). Used for: d_CT, q_CT and mu_CT from the density
  difference, `transition_densities.ES_densities`.
- M. Head-Gordon, A. M. Grana, D. Maurice, C. A. White, "Analysis of Electronic Transitions as the
  Difference of Electron Attachment and Detachment Densities", *J. Phys. Chem.* **1995**, 99,
  14261-14270. DOI [10.1021/j100039a012](https://doi.org/10.1021/j100039a012). DOI checked; eq. 13
  checked for CIS/TDA (08/12/2026). Used for: the attachment and detachment densities,
  `transition_densities.attachment_detachment`.
- F. Furche, R. Ahlrichs, "Adiabatic time-dependent density functional methods for excited state
  properties", *J. Chem. Phys.* **2002**, 117, 7433-7447.
  DOI [10.1063/1.1508368](https://doi.org/10.1063/1.1508368). DOI checked; eq. 19 checked (08/12/2026):
  the unrelaxed difference density of TD-DFT with X and Y, the code's formula. Erratum: *J. Chem.
  Phys.* **2004**, 121, 12772, DOI [10.1063/1.1824903](https://doi.org/10.1063/1.1824903) (a factor 1/2
  in the energy-weighted matrix W only). The paper also notes that the relaxation part "is often of
  the same order of magnitude as the unrelaxed part". Used for: `transition_densities.attachment_detachment`.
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
  DOI [10.1063/1.1733166](https://doi.org/10.1063/1.1733166). DOI checked; eq. 1 checked (08/12/2026):
  A = (8 pi^2 e^2 / m c) n^2 (g_l/g_u) nu^2 f, the code's factor with n = 1 and g_l = g_u = 1. Used for:
  the radiative rates of the optimized excited states, `units.RADIATIVE_RATE_PER_F_CM1_SQUARED`,
  `optimized_excited_states.compute_phosphorescence`, `relaxed_states` (fluorescence, 17/12/2026).
## Spectra

- P. J. Stephens, N. Harada, "ECD cotton effect approximated by the Gaussian curve and other
  methods", *Chirality* **2010**, 22, 229-233 (online 2009).
  DOI [10.1002/chir.20733](https://doi.org/10.1002/chir.20733). DOI checked; equations 1, 2 and 4-6
  checked: the CD bands were rewritten from them on 29/11/2026 (`spectra.CD_heights`; constant
  `units.R_PER_CD_AREA` from their eq. 1a). Used for: CD and CPL spectra.
- J. Autschbach, "Computing chiroptical properties with first-principles theoretical methods: Background and
  illustrative examples", *Chirality* **2009**, 21, E116-E152.
  DOI [10.1002/chir.20789](https://doi.org/10.1002/chir.20789). DOI checked (16/12/2026); read: in a finite basis the
  rotatory strengths in the length gauge depend on the origin, those in the velocity gauge do not. Used for: the
  gauge of the CD and CPL spectra, `chiroptics.spectrum_rotatory_strengths`.
- G. Pescitelli, T. Bruhn, "Good Computational Practice in the Assignment of Absolute Configurations by TDDFT
  Calculations of ECD Spectra", *Chirality* **2016**, 28, 466-474.
  DOI [10.1002/chir.22600](https://doi.org/10.1002/chir.22600). DOI checked (16/12/2026); read (p. 470): the two gauges
  converge to each other with the basis set. Used for: the same.
- Gaussian, Inc., "Creating UV/Visible Plots from the Results of Excited States Calculations",
  technical note, https://gaussian.com/uvvisplot/ (updated 21/06/2017). No DOI; equations 1-5 checked:
  the absorption bands were rewritten from them on 29/11/2026 (`spectra.absorption_heights`).
  Used for: absorption, emission and phosphorescence spectra.
- P. Sperber, W. Spangler, B. Meier, A. Penzkofer, "Experimental and theoretical investigation of tunable picosecond pulse
  generation in longitudinally pumped dye laser generators and amplifiers", *Opt. Quantum Electron.* **1988**, 20, 395-431.
  DOI [10.1007/bf00632467](https://doi.org/10.1007/bf00632467). DOI checked; eq. 1 read (17/12/2026): stimulated emission
  cross section = lambda^4 E(lambda) / (8 pi n^2 c tau_rad), E in photons, of area 1. Used for: the meaning of the emission
  spectrum, `spectrum_plots.plot_emission`.

- D. Jacquemin, I. Duchemin, X. Blase, "0-0 Energies Using Hybrid Schemes: Benchmarks of TD-DFT, CIS(D), ADC(2), CC2, and
  BSE/GW Formalisms for 80 Real-Life Compounds", *J. Chem. Theory Comput.* **2015**, 11, 5340-5359.
  DOI [10.1021/acs.jctc.5b00619](https://doi.org/10.1021/acs.jctc.5b00619). DOI checked; section 2 and eqs. 1-8 read
  (17/12/2026, open access): adiabatic and 0-0 energies in equilibrium with the solvent, vertical transitions out of
  equilibrium; linear response overestimates the effect of the solvent. Used for: `relaxed_states`.

## Conceptual DFT and charges

- R. G. Parr, W. Yang, "Density functional approach to the frontier-electron theory of chemical
  reactivity", *J. Am. Chem. Soc.* **1984**, 106, 4049-4050.
  DOI [10.1021/ja00326a036](https://doi.org/10.1021/ja00326a036). DOI checked; eq. 5 read (f+ as a
  derivative from the right), the code's finite differences rho(N+1) - rho(N), rho(N) - rho(N-1). Used
  for: the Fukui functions f+ and f-, `conceptual_dft.fukui_function`.
- W. Yang, W. J. Mortier, "The use of global and local molecular parameters for the analysis of the
  gas-phase basicity of amines", *J. Am. Chem. Soc.* **1986**, 108, 5708-5711.
  DOI [10.1021/ja00279a008](https://doi.org/10.1021/ja00279a008). DOI checked; condensed f+ and f-
  checked (08/12/2026): populations, so charge(N) - charge(N+1) with partial charges. Used for:
  `conceptual_dft.CDFT_plus_indices`, `CDFT_minus_indices`.
- C. Morell, A. Grand, A. Toro-Labbé, "New Dual Descriptor for Chemical Reactivity", *J. Phys.
  Chem. A* **2005**, 109, 205-212. DOI [10.1021/jp046577a](https://doi.org/10.1021/jp046577a).
  DOI checked; eq. 19 checked (08/12/2026): Delta f = f+ - f-, positive on electrophilic sites. Used
  for: the dual descriptor, on the grid and condensed, `conceptual_dft`.
- V. Tognetti, C. Morell, P. W. Ayers, L. Joubert, H. Chermette, "A proposal for an extended dual
  descriptor: a possible solution when Frontier Molecular Orbital Theory fails", *Phys. Chem. Chem.
  Phys.* **2013**, 15, 14465. DOI [10.1039/c3cp51169c](https://doi.org/10.1039/c3cp51169c). DOI checked;
  read: a known limit of the dual descriptor (nitrobenzene, isoquinoline), not a correction.
- R. G. Parr, R. G. Pearson, "Absolute hardness: companion parameter to absolute
  electronegativity", *J. Am. Chem. Soc.* **1983**, 105, 7512-7516.
  DOI [10.1021/ja00364a005](https://doi.org/10.1021/ja00364a005). DOI checked; eq. 5 read: eta =
  (I - A)/2, twice smaller than the code's convention (Parr 1999); named in the report (audit point A4 b).
- R. G. Parr, L. v. Szentpály, S. Liu, "Electrophilicity Index", *J. Am. Chem. Soc.* **1999**, 121,
  1922-1924. DOI [10.1021/ja983494x](https://doi.org/10.1021/ja983494x). DOI checked; eqs. 3, 5, 6, 7
  checked (08/12/2026): eta = I - A, omega = mu^2/2 eta, DeltaN_max = (I + A)/2(I - A), the code's
  formulas. Used for: `conceptual_dft.CDFT_indices`.
- P. K. Chattaraj, U. Sarkar, D. R. Roy, "Electrophilicity Index", *Chem. Rev.* **2006**, 106,
  2065-2091. DOI [10.1021/cr040109f](https://doi.org/10.1021/cr040109f). DOI checked; eq. 6 read: eta =
  I - A in the electrophilicity literature since Parr 1999.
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
  DOI [10.1021/ja00260a006](https://doi.org/10.1021/ja00260a006). DOI checked; paper not read; that it is
  the origin of the 0.001 e/bohr^3 contour is stated by Politzer and Murray 2002 (below, ref. 112).
  Used for: the surface of the MEP map, `mep_surface`.
- P. Politzer, J. S. Murray, "The fundamental nature and role of the electrostatic potential in atoms
  and molecules", *Theor. Chem. Acc.* **2002**, 108, 134-142.
  DOI [10.1007/s00214-002-0363-9](https://doi.org/10.1007/s00214-002-0363-9). DOI checked; read: "We
  prefer to follow Bader et al. and use an outer contour of the electronic density, normally 0.001
  e/bohr3 ... 0.002 e/bohr3 would serve equally well". Used for: the convention of the MEP surface.
- T. Lu, F. Chen, "Multiwfn: A multifunctional wavefunction analyzer", *J. Comput. Chem.* **2012**, 33,
  580-592. DOI [10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885). DOI checked. The program named
  in the comments of `mep_surface` and `visualization_engine.wavefunction` for the convention of the
  surface.

## Geometry

- W. Kabsch, "A solution for the best rotation to relate two sets of vectors", *Acta Cryst. A*
  **1976**, 32, 922-923. DOI [10.1107/S0567739476001873](https://doi.org/10.1107/S0567739476001873).
  DOI checked; read. Correction: W. Kabsch, "A discussion of the solution for the best rotation to
  relate two sets of vectors", *Acta Cryst. A* **1978**, 34, 827-828,
  DOI [10.1107/S0567739478001680](https://doi.org/10.1107/S0567739478001680) (DOI checked): the best
  orthogonal matrix can be a reflection; the code keeps det +1. Used for: the superposition of the
  geometries (conformer check, audit point A2; orientation of the pictures),
  `utility_services.geometry.kabsch_rotation`, `atom_order`, `scene_3d`.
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
