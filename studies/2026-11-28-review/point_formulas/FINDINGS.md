# Formulas of the code against their papers (D3 + A4), 08/12/2026

Thomas's request (08/12): check the formulas and the references together, against the papers themselves
(provided by him, not redistributed here; cited in docs/references.md). Also the papers that criticize or
correct them (found by web search, every DOI checked in Crossref). READ ONLY: no code changed.

## F1. Conceptual DFT: hardness, electrophilicity (conceptual_dft.CDFT_indices) -> convention, A4 b
- Code: Chi = (I + A)/2, Eta = I - A, Omega = Chi^2 / (2 Eta), DeltaN = Chi / Eta (eV; DeltaN no unit).
- Parr, Szentpaly, Liu 1999 (JACS 121, 1922): eta = (d2E/dN2) (no 1/2), eq. 6 "mu = -(I+A)/2 and eta = I - A",
  eq. 3 omega = mu^2 / 2 eta, eq. 7 omega_gs = (I+A)^2 / 8(I-A), eq. 5 DeltaN_max = (I+A) / 2(I-A).
  The code reproduces eqs. 3, 5, 6, 7 exactly (ground-state parabola model).
- Parr, Pearson 1983 (JACS 105, 7512): eq. 5 eta = 1/2 (I - A), eq. 6 2 eta = (d mu / dN). Half the value of
  the code.
- Verdict: no error; the code follows Parr 1999, whose eta is twice that of Parr-Pearson 1983. The report must
  name the convention and cite Parr 1999 (A4 b). Review to read for the usage since then: Chattaraj, Sarkar,
  Roy, Chem. Rev. 2006, 106, 2065 (10.1021/cr040109f) - not provided.
- Ions: reactivity.py:270-274 picks the ions by charge (SP plus = one more electron), so A = E(N) - E(N+1)
  and I = E(N-1) - E(N) whatever the file names (tests/data calls SPplus the cation: naming only).

## F2. Fukui functions and dual descriptor (conceptual_dft.fukui_function, dual_descriptor, CDFT_*_indices)
- Parr, Yang 1984 (JACS 106, 4049) eq. 5: f+ = (d rho / dN)+ (derivative from the right; OCR of eq. 6 for f-
  unreadable). Code: f+ = rho(N+1) - rho(N), f- = rho(N) - rho(N-1): the finite-difference approximation.
- Condensed: code f+_k = q_k(N) - q_k(N+1) (Mulliken, Hirshfeld): Yang, Mortier, JACS 1986, 108, 5708
  (10.1021/ja00279a008, DOI checked; paper not read) is the usual source - to cite.
- Morell, Grand, Toro-Labbe 2005 (JPCA 109, 205) eq. 19: Delta f = f+ - f-, > 0 site favoured for a nucleophilic
  attack (electrophilic site), < 0 nucleophilic; integral 0 (eq. 20). Code: f+ - f-, same sign; colours comment
  (parameters.py) consistent.
- Tognetti, Morell, Ayers, Joubert, Chermette, PCCP 2013, 15, 14465 (10.1039/c3cp51169c): not a correction; a limit:
  where frontier-orbital theory fails (nitrobenzene, isoquinoline) the usual dual descriptor gives the wrong
  site; they propose an extension from excited-state densities. -> document as a known limit.

## F3. Charge-transfer indices d_CT, q_CT, mu_CT (transition_densities.ES_densities)
- Le Bahers, Adamo, Ciofini 2011 (JCTC 7, 2498) eqs. 1-7: rho+ / rho- by sign of Delta rho, barycentres R+ and R-
  (eqs. 4-5), D_CT = |R+ - R-| (eq. 6), q_CT = integral rho+, mu_CT = D_CT q_CT (eq. 7). Code identical.
- Density: the paper takes Delta rho = rho_EX - rho_GS from Gaussian TD-DFT densities through cubegen, without
  saying relaxed or unrelaxed; the code uses the unrelaxed difference (attachment - detachment).
- Maschietto, Campetella, Frisch, Scalmani, Adamo, Ciofini, J. Comput. Chem. 2018, 39, 735 (10.1002/jcc.25144;
  same group; not provided): relaxed and unrelaxed densities agree qualitatively but differ largely in D_CT for
  states of strong CT character (per the abstract). -> the report must say "unrelaxed" (A4 d); magnitude to read.
- Known limits (to document): D_CT vanishes for centrosymmetric CT (symmetric charge-resonance states).

## F4. Lambda (transition_densities.ES_densities)
- Peach, Benfield, Helgaker, Tozer 2008 (JCP 128, 044118) eqs. 2-4: Lambda = sum_ia kappa_ia^2 O_ia / sum_ia
  kappa_ia^2, kappa = X + Y, O_ia = integral |phi_i| |phi_a|, summed over ALL occupied-virtual pairs.
- Code: same formula on the main pairs only (edd_amplitudes: |X| >= 0.1 on cclib's values, i.e. 0.071 as printed
  for restricted Gaussian), also when the log prints every amplitude. -> DIFFERENCE from the definition: to
  measure (the logs of studies/2026-12-08-amplitude-completeness print every amplitude), then a [science] point
  if it matters.
- Limits (to document): Lambda separates local and Rydberg excitations but CT ones spread over almost the whole
  range (Peach 2008 itself; Moore, Sun, Govind, Kowalski, Autschbach, JCTC 2015, 11, 3305,
  10.1021/acs.jctc.5b00335: "CT-like" excitations).

## F5. Density difference, attachment / detachment (transition_densities.attachment_detachment)
- Head-Gordon, Grana, Maurice, White 1995 (JPC 99, 14261): CIS only; difference density with oo and vv blocks
  only (eq. 13, an image in the PDF), detachment = eigenvectors of the oo block (negative eigenvalues), attachment
  of the vv block. Code for TDA: X X^T and X^T X: matches.
- Code for full TD-DFT adds Y: X X^T + Y Y^T, X^T X + Y^T Y. Not in Head-Gordon. Expected source: Furche 2001,
  JCP 114, 5982 (10.1063/1.1353585: unrelaxed difference density of TD-DFT response) or Plasser, Wormit, Dreuw
  2014, JCP 141, 024106 (10.1063/1.4885819). Not provided: to read.

## F6. NTO (nto.build_nto_pairs; transition_densities.transition_orbital_pairs)
- Martin 2003 (JCP 118, 4775) eqs. 1-8: T_ia (CIS = TDA), eigenvectors of T T^dagger and T^dagger T (= SVD of T),
  eigenvalues lambda in [0, 1]. Code (X only, "X-only convention") = Martin for TDA.
- Full TD-DFT: Martin names RPA/TDDFT but derives for CIS only; the code's NTO use X, the transition density pairs
  X + Y. Convention to state; Plasser 2014 (above) treats it - to read.

## F7. MEP surface 0.001 e/bohr^3 (mep_surface) -> A4 e
- Politzer, Murray, Theor. Chem. Acc. 2002, 108, 134 (10.1007/s00214-002-0363-9, provided): "We prefer to follow
  Bader et al. [112] and use an outer contour of the electronic density, normally rho(r) = 0.001 e/bohr3 ...
  Other contours of low magnitudes, e.g. 0.002 e/bohr3, would serve equally well [113]"; [112] = Bader, Carroll,
  Cheeseman, Chang, JACS 1987, 109, 7968. -> the attribution of the code is right; cite Politzer-Murray 2002
  (instead of the WIREs 2011 overview, not read) and Bader 1987 (paper not provided).
- Murray-Sen 1996 (book, 681 p.): not needed.

## F8. Not provided yet
- Strickler, Berg 1962 (radiative rate, place of n^2: A4 a). Literature: k_r scales with n^2 for allowed
  transitions, sometimes less (no TD-DFT-specific correction found).
- Kabsch 1976 (the code can also be checked against an analytical test).
- Furche 2001, Plasser 2014, Maschietto 2018 (F3, F5, F6); Chattaraj 2006 (F1, optional); Yang-Mortier 1986 (F2).

## Second batch of papers (08/12/2026, provided by Thomas)
- F1 (convention): Chattaraj, Sarkar, Roy, Chem. Rev. 2006, 106, 2065, eq. 6: eta = I - A (the electrophilicity
  literature since Parr 1999); "the 1/2 factor [of omega = chi^2/2 eta] arises due to the definition of hardness
  used here". Code = that convention. A4 b: name it ("eta = I - A, Parr 1999; half of Parr-Pearson 1983").
- F2: Yang, Mortier, JACS 1986, 108, 5708: condensed f+_k = q_k(N+1) - q_k(N), f-_k = q_k(N) - q_k(N-1), q the
  Mulliken gross (electron) populations. Code with partial charges: charge(N) - charge(N+1) = same quantity. OK.
- F3: Maschietto et al., J. Comput. Chem. 2018, 39, 735, conclusions: unrelaxed and relaxed D_CT agree
  qualitatively; quantitatively only for moderate CT (about 4-5 A); beyond, the relaxed density is "warmly
  recommended"; independent of the functional. A4 d: say "unrelaxed" and this limit.
- F5 CONFIRMED: Maschietto 2018 eq. 8 (unrelaxed T of TD-DFT, after Furche): T_ab = 1/2 sum_i [(X+Y)_ia (X+Y)_ib
  + (X-Y)_ia (X-Y)_ib], T_ij the same over a with the opposite sign, T_ia = 0 -> X^T X + Y^T Y and -(X X^T + Y Y^T),
  the code's formulas. Original source: Furche, Ahlrichs, JCP 2002, 117, 7433 (10.1063/1.1508368; erratum JCP
  2004, 121, 12772, 10.1063/1.1824903): not provided. Furche 2001 (provided) gives the density-matrix response, not
  this formula.
- F6: Plasser, Wormit, Dreuw 2014, eq. 53: NTO = SVD of the TRANSITION density matrix, any method. For full TD-DFT
  that is X + Y: transition_orbital_pairs (X + Y) follows it; nto.build_nto_pairs (X only) departs from it when
  the log prints Y (Gaussian IOp(9/40)): to measure, possible [science] point.
- F8 Strickler, Berg 1962, eq. 1: A = 8 2303 pi c nu^2 n^2 (g_l/g_u) integral(eps dnu) / N; with f = (2303 m c^2 /
  pi e^2 N) integral(eps dnu): A = (8 pi^2 e^2 / m c) n^2 (g_l/g_u) nu^2 f = units.RADIATIVE_RATE_PER_F_CM1_SQUARED
  with n = 1, g_l = g_u = 1 (one SOC sublevel each). Their eq. 22 for broad bands uses <nu_f^-3>^-1 instead of nu^2.
  A4 a: write n = 1 (vacuum) and the narrow-band form in the caption.
- Kabsch 1976 gives the best orthogonal transformation, which can be a reflection; the correction is Kabsch, Acta
  Cryst. A 1978, 34, 827 (10.1107/S0567739478001680, DOI checked): the code applies it (geometry.kabsch_rotation:
  sign of the determinant, det +1).
- Moore et al. 2015 (Lambda): limits only (CT-like excitations), to document.
- F5 CLOSED on the original source: Furche, Ahlrichs, JCP 2002, 117, 7433 (provided), eq. 19: unrelaxed difference
  density T_ab = 1/2 sum_i {(X+Y)_ia (X+Y)_ib + (X-Y)_ia (X-Y)_ib}, T_ij = -1/2 sum_a {...} = the code. Erratum JCP
  2004, 121, 12772 (provided): a factor 1/2 in the energy-weighted matrix W (eq. 24, gradients) only; T unaffected.
  For A4 d: "The Z vector contribution to P [relaxation] is often of the same order of magnitude as the unrelaxed
  part T and cannot be neglected" (Furche-Ahlrichs 2002, after eq. 23).

## Measurement of F4 and F6 (08/12/2026, approved; job 62106; lambda_nto.py, analyse.py -> analyse.txt)
11 cases, 100 states, logs with every amplitude printed (point_2b runs + existing pairs). Self-check: this
script's Lambda on the main pairs equals the report's (ES_densities) to 7.5e-10 on 100 states; pairs below
|k| = 1e-3 carry at most 7.2e-4 of sum k^2.
- F4 Lambda: Peach (all pairs, up to 1394 for push-pull n6) against the report on the default log: median
  |difference| 0.001, 90th percentile 0.007, max 0.032 (acetone Gaussian S5: 0.772 -> 0.740; H2CO S4 0.830 -> 0.801);
  the report is always slightly higher (mean +0.002). Verdict: the restriction to the main pairs is a deviation
  from the definition without practical effect: document it (docstring, references.md), no [science] change.
- F6 NTO (Gaussian full TD-DFT, 74 state-spins): 12 are degenerate (first two singular values within 0.01): the
  first pair is not unique there, overlaps meaningless (O2, ferrocene). On the 62 others: hole and electron NTO of
  X and of X + Y overlap >= 0.980 (10th percentile 0.996): same pictures. The weight of the first pair (printed in
  the report) differs: median 0.004, 90th percentile 0.050, max 0.234 (O2 S9/S10: 0.760 with X, 0.527 with X + Y,
  sum Y^2 / sum X^2 = 0.10); 5 state-spins above 0.05. Only for logs that print Y (Gaussian IOp(9/40)): the default
  printing gives almost no Y. Candidate [science] point: NTO from X + Y when Y is printed (Plasser 2014 eq. 53, and
  the same matrix as transition_orbital_pairs), to present to the maintainer.
