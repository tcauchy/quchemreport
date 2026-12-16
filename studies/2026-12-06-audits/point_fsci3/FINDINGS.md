# F-SCI-3 study: R(length) vs R(velocity) in the CD/CPL spectra (started 14/12/2026)

Approved by Thomas Cauchy (14/12): "Ok for the study. As far as I remember, velocity is known
as the safer one. But it is above all when the two disagree that something should be shown."

## What the report does today (code read 14/12, master 0ec9d8a)

- The transitions table shows R(length) (cclib etrotats) and R(velocity) (computed from the velocity and magnetic
  transition dipoles, chiroptics.rotatory_strengths_velocity, checked against the values printed by Gaussian and
  ORCA).
- The label of the transition-density picture says "(sign uncertain)" when the two gauges have opposite signs
  (report_generator/excited_states.py:640-650).
- The CD and CPL spectra and the dissymmetry factor g use R(length) only; their captions do not name the gauge;
  the status table says "computed" (audit finding F-SCI-3).

## Measured on every test log with both gauges (gauges.py, gauges.tsv, 58 logs)

States with |R| >= 1 (10^-40 cgs) in either gauge and opposite signs; share = their sum of |R(length)| over the
log's sum of |R(length)|:

| Log | Method | States | Disagreeing | Share | States: R(length) / R(velocity) |
|---|---|---:|---:|---:|---|
| orca6/camphor/TD | ORCA 6.1 TDA (default) | 10 | 2 | 0.10 | S2 -3.54/+4.22, S5 -0.44/+1.40 |
| orca6/camphor/OPT_ES1 | ORCA 6.1 TDA | 5 | 2 | 0.29 | S1 +3.11/-3.73, S3 -9.47/+4.09 |
| orca6/hcfclbr/TD (and TD_T, TD_SOC) | ORCA 6.1 TDA | 10 (20) | 5 | 0.34 | S1 -0.48/+9.99, S2 +0.30/-12.32, S5 -2.14/+2.26, S6 +7.67/-6.21, S7 -10.50/+15.07 |
| orca6/hcfclbr/TD_tda | ORCA 6.1 TDA, NoUseSym | 10 | 3 | 0.32 | S5 -2.20/+2.11, S6 +8.10/-5.71, S7 -10.71/+14.71 |

None in any Gaussian log (full TD-DFT): camphor TD (10 states) and OPT_ES1 (5), HCFClBr TD, TD_full, TD_T,
TD_mirror, TD_permuted (10 each), dye07 (validation/calculs_20261127/selection, 30 states).
(The audit's hcfclbr_g09 S1 +0.64/-0.55 is below the threshold of 1.) CORRECTION (14/12, same day): the
[6]helicene log (validation/calculs_20261127/selection/helicene6.log) was first counted here as "20 states, none";
it is no evidence: cclib returns its last TD block, the triplets, whose R are all 0 in both gauges.
Every disagreement is in an ORCA log, and every chiral ORCA log in tests/data is TDA (ORCA's default:
"Tamm-Dancoff approximation ... operative" even without "tda true"); there is no chiral ORCA full TD-DFT log
and no chiral Gaussian TDA log. So the data cannot yet tell TDA from program.

## Experiment: TDA, not the program (job 63217, calcs/, gauges_experiment.tsv)

Same molecules, levels and geometries as tests/data (ORCA 6.1 PBE0/def2-SVP, Gaussian 09 D.01 PBE1PBE/6-31G(d)),
10 states; the TDA switch only:

| Molecule | ORCA TDA (tests/data) | ORCA full (tda false) | Gaussian full (tests/data) | Gaussian TDA |
|---|---|---|---|---|
| camphor | 2 states (share 0.10) | 0 | 0 | 3: S2 -5.45/+2.86, S3 -4.98/+0.81, S7 +1.99/-0.49 (0.39) |
| HCFClBr | 5 states (0.34) | 0 | 0 | 3: S5 -0.73/+3.33, S6 +10.68/-3.85, S7 -15.86/+4.49 (0.31) |

So with full TD-DFT (RPA) the two gauges agree in sign for every state with |R| >= 1 in both programs (HCFClBr
ORCA full: R(length) / R(velocity) = -1.26/-2.49, 6.78/8.97, -10.39/-9.27, 7.84/4.43, -11.33/-7.09, ...; the only
opposite pair is S5 -0.96/+0.67, below 1); with TDA they disagree in both programs, on the same states of HCFClBr
(S6, S7). ORCA's default is TDA, so the ORCA reports are the ones exposed. Whether a reference states that TDA
breaks the length/velocity equivalence: to be confirmed (Furche & Ahlrichs, J. Chem. Phys. 2002, 117, 7433, doi:10.1063/1.1508368, read:
defines TDA as Y = 0, says nothing on the gauges).

## Literature (only what was read)

Read in full text (papers provided by Thomas Cauchy, not redistributed here, 14/12):
- Pescitelli, Bruhn, Chirality 2016, 28, 466, doi:10.1002/chir.22600, p. 470 "Choice of the TDDFT Basis Set":
  "rotational strengths calculated from dipole length (DL) and velocity (DV) formalisms converge to each other when
  approaching basis set completeness [71], and most software packages provide results for DL and DV rotational
  strengths for a direct comparison." Ref. 71: Pecul, Ruud, Helgaker, Chem. Phys. Lett. 2004, 388, 110.
- Autschbach, Chirality 2009, 21, E116, doi:10.1002/chir.20789, "Origin Dependence of Chiroptical Properties":
  "in computations with a finite atomic-orbital (AO) basis, computed ORs and rotatory strengths ... are generally
  origin dependent"; the two common remedies are GIAOs and "the use of the 'velocity gauge' for the electric dipole
  moment integrals"; "rotatory strengths independent of the choice of the coordinate origin can be calculated in
  their velocity form"; "With incomplete basis sets eq. 19 is not exactly satisfied but the origin independence of
  the results is retained"; "It was suggested to use the difference between length and velocity results as a
  convenient measure for estimating the basis set errors on computed optical rotations in TD-DFT computations."
- Crawford, Stephens 2008 (PDF also added): see below.

Read through PubMed (abstracts):
- Crawford, Stephens, J. Phys. Chem. A 2008, 112, 1339, doi:10.1021/jp0774488: "origin-independent dipole-velocity
  and origin-dependent dipole-length representations" (CC optical rotations).
- Niemeyer, Caricato, Neugebauer, J. Chem. Phys. 2022, 156, 154114, doi:10.1063/5.0088922: an origin-invariant
  length gauge; "the common choice of placing the gauge origin in the center of mass of a molecule in conventional
  length-gauge calculations involving chiroptical properties might not be optimal"; velocity gauge named "the
  established velocity gauge representation".
- Srebro-Hooper, Autschbach, Annu. Rev. Phys. Chem. 2017, 68, 399 (doi:10.1146/annurev-physchem-052516-044827):
  not read (blocked, no PDF).
- Gaussian TD page (gaussian.com/td, G16 C.01): sample output with R(length) only, no gauge guidance. ORCA 6.0
  manual: no guidance read on the gauge of rotatory strengths.
Not yet established from a source read: which gauge the literature recommends for TD-DFT ECD, and whether TDA
breaks the length/velocity equivalence (expected from theory; to confirm by the experiment and a reference).

## Calibration of the "gauges disagree" rule (calibrate.py, calibrate.tsv; 14/12/2026)

Approved by Thomas Cauchy (14/12): R(velocity) for the main curve; a spectrum-level rule, 10 % "a calibrer".
Measure per log: the CD curves of both gauges (report functions, FWHM 3000 cm-1); a band = a local extremum of
|curve| of either gauge; worst = the largest height (relative to the maximum of its own curve) of a band whose sign
the other curve contradicts. Chiral molecules (where the report draws CD):

| Logs | Method | worst contradicted band |
|---|---|---:|
| orca6 camphor TD; hcfclbr TD, TD_T, TD_SOC, TD_tda | ORCA TDA | 100 % |
| orca6 camphor OPT_ES1 (absorption at the S1 geometry) | ORCA TDA | 65.7 % |
| calcs g09 hcfclbr_TDA / camphor_TDA | Gaussian TDA | 75.5 % / 58.7 % |
| calcs orca6 camphor_TD_full / hcfclbr_TD_full | ORCA full TD-DFT | 6.7 % (154 nm) / 0 |
| gaussian camphor TD, OPT_ES1; hcfclbr TD, TD_full, TD_T, TD_mirror, TD_permuted; biphenyl TD; dye07 | Gaussian full | 0 |

A threshold between 6.7 % and 58.7 % separates every TDA log from every full TD-DFT log; 10 % does, with the
largest full TD-DFT value (6.7 %) below it. Achiral molecules give noise (acetone ORCA: max |R| 0.2-0.4, worst up to
100 % relative to that noise): the report draws no CD for them (chirality from the geometry), so the rule applies
only to the spectra drawn. CPL is one band (the emitting state): the rule reduces to opposite signs of that state
(camphor ORCA OPT_ES1 S1 +3.11 / -3.73: flagged). [6]helicene: no evidence (last TD block = triplets, R = 0).

## g in the velocity gauge; what full TD-DFT costs in ORCA (14/12/2026)

Thomas Cauchy (14/12): "Si g serait mieux en velocity, est-ce possible de faire TDIP en velocity ? Sinon afficher
les deux g. Phrase TDA: attention il faut alors indiquer que tda false ne permet par contre pas le calcul des EDD".
- TDIP picture: it draws the charge transition density, whose first moment is the length transition dipole
  (transition_densities.ES_densities); the velocity dipole <0|del|n> is not the moment of a density, so a
  "velocity TDIP" would be an arrow without its density. Hence both g, each from one gauge:
  g(length) = 4 R(length) / D(length) (today), g(velocity) = 4 R(velocity) / D(velocity), D(velocity) = |p|^2 / dE^2
  (atomic units). Check against ORCA's own print (calcs/orca6/camphor_TD_full.out, ABSORPTION SPECTRUM VIA
  TRANSITION VELOCITY DIPOLE MOMENTS): fosc(P2) = 2/3 P2 / E, S2 2/3 x 0.00466 / 0.257480 = 0.01207 (printed
  0.012075615); P2 / E^2 = 0.0703 au against D2 = 0.07142 au (length) for the same state.
- ORCA full TD-DFT prints only the weights of the excitations, not the signed coefficients, in 6.1
  (calcs/orca6/camphor_TD_full.out) and 7.0 (calcs/orca7/camphor_TD_full.out, job 63240), by default
  ("41a -> 42a : 0.975206"): from such a log the report has no EDD, Lambda, d_CT, q_CT, transition density
  (TDIP picture, hence no g in the pictures) or NTO. Whether an ORCA 7 option prints them: not checked (audit P4).

## ORCA 7.0 with tda false: output and orca_2json (orca7_rpa/, job 63242 + srun, 14/12/2026)

Same inputs as the ORCA 6.1 test of 04/12 (validation/revue_complete_20261128/point_1.3/orca_rpa_print, H2CO,
PBE0/def2-SVP, 5 roots):
- Output: weights only, with TPrint 1e-4 ("4a -> 8a : 0.001854", "6a -> 10a : -0.000102": signed X^2 - Y^2) and
  with PrintLevel 5; no coefficient. As ORCA 6.1.
- orca_2json RPA_tprint.gbw (ORCA 7 wants the .gbw name; "orca_2json RPA_tprint" fails: "Cannot open GBW file"):
  per root "X+Y" and "X-Y" (6 x 30, OrbWin), "TDA": false. Unlike ORCA 6.1 (04/12: sum 0.92, state 1 0.920 against
  0.997 printed), (X+Y)(X-Y) now reproduces the printed weights exactly: root 1 7a->8a 0.997481 and 4a->8a 0.001854
  (as printed), sum 1.000000 for roots 1 and 2. So the signed amplitudes of ORCA full TD-DFT exist in ORCA 7.0,
  in a JSON file made from the .gbw, not in the output. Using them = audit P4 (reading outside cclib: a layer
  decision for Thomas, or a cclib reader), a separate point.

## Which gauge is closer to the converged value? Basis series, full TD-DFT (basis/, job 63243, converge.txt)

Thomas Cauchy (14/12): "En valeur qui est le plus vrai entre les deux ?". ORCA 6.1 PBE0 tda false, 20 roots,
geometries of tests/data; CD curves (report functions) compared over the window common to all bases (relative RMS
distance to the curve of the largest basis):

| Molecule | Basis | length vs ref | velocity vs ref | length vs velocity (same basis) |
|---|---|---:|---:|---:|
| HCFClBr | def2-SVP | 1.15 | 1.12 | 0.31 |
| | def2-TZVP | 0.88 | 0.89 | 0.07 |
| | def2-TZVPD | 0.53 | 0.52 | 0.02 |
| | def2-QZVPPD (ref) | 0 | 0 | 0.00 |
| camphor | def2-SVP | 0.48 | 0.53 | 0.13 |
| | def2-TZVP | 1.13 | 1.16 | 0.07 |
| | def2-TZVPD (ref) | 0 | 0 | 0.01 |

- In full TD-DFT the two gauges converge to the same values (HCFClBr S3 at def2-QZVPPD: +14.28 / +14.34), as
  Pescitelli and Bruhn 2016 state.
- In a small basis neither gauge is closer to the converged value (HCFClBr SVP 1.15 vs 1.12; camphor SVP 0.48 vs
  0.53): the basis error (energies and intensities, diffuse states moving in) is 3 to 4 times the gap between
  the gauges, which shrinks with the basis (0.31, 0.07, 0.02, 0).
- So the reason to draw R(velocity) is its independence of the origin chosen by the program (Autschbach 2009),
  not a better value; the gap between the gauges underestimates the basis error.

## TDA: the gauges do not converge, and R(velocity) is the farther from full TD-DFT (basis_tda/, 14-15/12/2026)

HCFClBr, ORCA 6.1 PBE0 tda true, same bases (job 63272, basis_tda/converge.txt, tda_vs_full.txt):
- At def2-QZVPPD the two gauges still differ (relative distance 0.59): S1 +1.50 / +16.38, S2 -1.43 / -21.23,
  S3 +9.82 / +6.21, against full TD-DFT +1.14/+1.16, -3.23/-3.29, +14.28/+14.34. TDA breaks the length/velocity
  equivalence intrinsically, not through the basis.
- Distance of the TDA curves to the full TD-DFT curve of the same basis (isolates the TDA error): length 0.48,
  0.40, 0.20, 0.21; velocity 1.31, 1.72, 0.72, 0.74 (SVP, TZVP, TZVPD, QZVPPD). R(length) in TDA is 2.5 to 4 times
  closer to full TD-DFT than R(velocity) in TDA. In def2-SVP the signs of S1 and S2 are right in velocity and wrong
  in length, but with magnitudes 9 and 4 times too large.
- Consequence for the approved plan ("velocity main curve"): for TDA logs (ORCA's default) R(velocity) is not the
  better curve. To present to Thomas before committing commit 2 (e.g. velocity for full TD-DFT, length for TDA,
  both drawn when they disagree). Camphor TDA series (def2-SVP, TZVP, TZVPD; job 63278, basis_tda/cam/) running at
  closing, to compare with basis/ (full) the same way (tda_vs_full.py, adapt the molecule and reference basis).

Camphor, ORCA 6.1 PBE0, def2-SVP/TZVP/TZVPD, inputs of basis/ with tda true only (job 63278, 15/12/2026;
basis_tda/tda_vs_full_camphor.py -> tda_vs_full_camphor.txt; reference basis def2-TZVPD, the largest full series):
- Distance of the TDA curves to the full TD-DFT curve of the same basis: length 0.25, 0.18, 0.14; velocity 1.03,
  1.01, 0.79. Camphor confirms HCFClBr, more clearly: in TDA, R(length) is 4 to 6 times closer to full TD-DFT.
- The two TDA gauges never converge (distance between them 1.66, 1.25, 1.02): in TDA velocity has the wrong sign
  for S6 even at def2-TZVPD (+3.37 against -2.80 in full TD-DFT), length the right sign for S1-S4 and S6 in the
  three bases where full TD-DFT is stable; the only TDA length sign error at def2-TZVPD is S5 (+0.39 against
  -0.06, a state of R ~ 0).
- In full TD-DFT the two gauges agree within 3 % from def2-TZVP on (S1 +3.98/+4.04 ... S6 +5.50/+5.52).
- cclib reads the method in metadata["excited_states_method"] for both programs: Gaussian from DFT=/DoRPA=
  (TD-DFT, TDA, RPA, CIS), ORCA from the "Tamm-Dancoff approximation" line (TD-DFT, TDA, RPA, CIS). Checked on
  basis/ (TD-DFT), basis_tda/cam (TDA), calcs/g09/*_TDA.log (TDA), calcs/orca6|7/*_TD_full.out (TD-DFT).
Conclusion for commit 2: velocity is the better main curve only for full linear response (TD-DFT, RPA); for the
Tamm-Dancoff family (TDA, CIS), length is. Decision to ask Thomas.
