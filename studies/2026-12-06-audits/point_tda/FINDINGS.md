# Point TDA / ORCA: printing cutoff of the amplitudes without de-excitations (14/12/2026)

Approved by Thomas Cauchy ("yes, run the TDA and ORCA measurement"). Read only for QuChemReport (installed ab30d67).

1. ORCA 7.0 tprint (job 63039, h2co PBE0/def2-SVP TDA): tprint 1e-6 / 1e-8 / 1e-10 accepted, normal termination,
   log size 102 / 105 / 106 kB; ORCA applies tprint to the weight c^2 and prints c with 8 decimals; cclib reads
   the smallest |c| 1.0e-3 / 1.0e-4 / 3.2e-5 (S1 sum c^2 0.9999969 / 0.99999999 / 1.00000000).
2. Reference runs (job 63040, runs/): ORCA 7.0 TDA tprint 1e-10 (h2co, acetone, camphor, O2, push-pull n = 6 at the
   Gaussian geometry), Gaussian 09 TDA IOp(9/40=5) (h2co, acetone, push-pull n = 6), Gaussian 09 full TD-DFT
   IOp(9/40=5) (push-pull n = 6). FACT: Gaussian 09 TDA prints down to |c| = 1e-4 only with IOp(9/40=5) (overlay
   9/40=5 read, smallest printed 0.0001 in h2co, acetone and push-pull; full TD-DFT prints down to 1e-5): for
   Gaussian TDA the reference is the 1e-4 truncation itself, its cut4 row is not a measurement.
3. compare_tda.py (job 63049, report code: ES_densities, build_nto_pairs), analyse_tda.py -> analyse_tda.txt.
   Relative L2 errors median / max (rhoT: states above 5 % of the log maximum; NTO: non-degenerate states):

| group | cutoff abs c | rhoT | EDD | dLambda max | d d_CT max (pm) | 1 - norm max | NTO dw1 max |
|---|---|---|---|---|---|---|---|
| ORCA TDA (45 states) | 0.1 (default tprint 0.01) | 0.28 / 0.65 | 0.072 / 0.23 | 0.0096 | 161 | 0.055 | 0.032 |
| | 1e-3 (tprint 1e-6) | 0.017 / 0.15 | 0.001 / 0.007 | 0.0002 | 0.38 | 0.0006 | 0.0005 |
| | 1e-4 (tprint 1e-8) | 0.0015 / 0.013 | 0.0001 / 0.0007 | 0.0000 | 0.03 | 0.0000 | 0.0000 |
| Gaussian TDA (25 states) | 0.1 (default) | 0.28 / 0.96 | 0.072 / 0.25 | 0.0077 | 270 | 0.082 | 0.053 |
| | 1e-3 (IOp(9/40=3)) | 0.017 / 0.16 | 0.0015 / 0.009 | 0.0002 | 0.81 | 0.0010 | 0.0008 |
| Gaussian full TD, push-pull n6 (ref 1e-5) | 1e-3 | 0.15 / 0.28 | 0.004 / 0.008 | 0.0012 | 1.2 | 0.0002 | 0.004 |
| | 1e-4 (IOp(9/40=4)) | 0.014 / 0.035 | 0.0006 / 0.0011 | 0.0000 | 0.11 | 0.0000 | 0.0001 |

Conclusions:
- Without Y the same two thresholds hold: at 1e-3 the density differences, Lambda, d_CT, the norm and the NTO are
  exact for any purpose, the transition density is not (up to 15-16 % for the push-pull n6, 12 % camphor ORCA).
- ORCA tprint 1e-6 (recommended by the report, the manual and capabilities.md) = |c| 1e-3: transition densities
  approximate on medium and large molecules; tprint 1e-8 (= |c| 1e-4): <= 1.3 % (camphor S9).
- Residual of IOp(9/40=4) in full TD-DFT (push-pull n6, the worst case of 14/12): median 1.4 %, max 3.5 % on rhoT,
  negligible elsewhere. The measurement of 14/12 against IOp(9/40=4) (25 % at 1e-3) is confirmed against 1e-5 (28 %).
