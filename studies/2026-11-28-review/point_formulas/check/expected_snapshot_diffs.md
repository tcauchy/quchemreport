# Commits f66e401 (F4 Lambda), 0a45b02 (F6 NTO), 3d18270 (A4 c CDFT), 77880d1 (A4 presentation), 3ae3147 (D3
# docstrings): differences expected against the snapshots of 143b8eb, written BEFORE the check (08/12/2026)

Values (values.json):
1. Tozer_lambda (and the Lambda inside ES_densities): every state with amplitudes changes at the rounding level
   (new summation order: matrix product by point chunks instead of np.sum per pair), relative 1e-14 or less.
   Beyond rounding only where a printed de-excitation has no excitation on the same pair: H2CO T2 of TD_T.log and
   of OPT_ET1.log (the only snapshot states with a printed Y; cases h2co_pov, h2co_si, h2co_text).
2. NTO weights and AO coefficients (nto_pairs): unchanged except H2CO T2 of TD_T.log / OPT_ET1.log if NTO are
   computed for them (X + Y instead of X).
3. CDFT (A, I, Chi, Eta, Omega, DeltaN, condensed): unchanged (every case has Mulliken charges).
4. Everything else (EDD, d_CT, q_CT, transition densities, dipoles, spectra, MEP): unchanged.

report.tex:
5. Text added: NTO caption (X + Y, Plasser), note of the excited-state table (Peach, Le Bahers, Furche-Ahlrichs,
   Maschietto), note under the CDFT table (Parr 1999 / Parr-Pearson 1983), MEP caption (Bader / Politzer-Murray),
   Fukui figure caption (Parr-Yang, Morell), condensed Fukui table title (Yang-Mortier), spectrum captions
   (absorption / emission / phosphorescence: Gaussian note; CD / CPL: Stephens-Harada), phosphorescence table
   (Strickler-Berg, n = 1): in the cases that have these sections.
6. Numbers printed in report.tex: unchanged (Lambda printed with 2 decimals: rounding changes cannot show),
   except possibly Lambda / NTO weight of H2CO T2 in the h2co cases if those states are shown.

Files (files.json): the .tex of every case; pictures unchanged except possibly the NTO pictures of H2CO T2
(h2co cases) if drawn; no warning except the new one for A < 0 (h2co*, hcfclbr*, o2*).

## Check 62124 (3ae3147 vs snapshots of 143b8eb), 08/12/2026: as expected
- 11/11 exit 0; environment identical; pictures unchanged everywhere (files.json: only the .tex).
- Values: 174 differences, all Lambda (Tozer_lambda and ES_densities[...][1]), at most 2.5e-15 relative
  (rounding). H2CO T2 (TD_T, OPT_ET1): the printed Y is on a pair that also has an X, so no change beyond
  rounding for Lambda nor NTO (prediction 1/2 allowed it; it did not happen). CDFT, EDD, d_CT, spectra: unchanged.
- report.tex: every added line contains one of the new references (Peach, Le Bahers, Furche, Maschietto, Parr,
  Szentpaly, Parr and Pearson, Bader, Politzer, Morell, Yang and Mortier, Stephens and Harada, uvvisplot,
  Strickler, refractive); no unexplained line; no printed number changed.
- Warnings: the new A < 0 one in h2co*, hcfclbr*, o2* only; Open Babel InChI warnings as before.
- Not covered by any snapshot: the NTO caption (no case draws NTO): the slow tests test_orca_nto_from_the_td_orbitals
  and test_triplet_nto_names build full PDFs with NTO.
