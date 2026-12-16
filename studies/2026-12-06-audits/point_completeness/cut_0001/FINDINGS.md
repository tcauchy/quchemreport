# Completeness commit 2: is IOp(9/40=3) enough? (14/12/2026)

Approved by Thomas Cauchy ("yes, run the measurement at 0.001"). Read only, installed code ab30d67. compare_cut.py
(job 63008; 63001 failed on tuple indexing of ExcitedStateDensities, fixed), analyse_cut.py -> analyse_cut.txt.
Reference: the 7 Gaussian full TD-DFT logs printed with IOp(9/40=4) of point 2b (65 states). The report's
ES_densities with X and Y truncated to |c| > 0.001 as printed (IOp(9/40=3)) and > 0.1 (default), same orbitals,
grid 0.15 bohr. Relative L2 errors against the reference; 4 states with rhoT < 5 % of the log maximum apart.

| truncation | rhoT median / max | EDD median / max | abs dLambda max | abs d d_CT median / max (pm) | 1 - (sum X^2 - sum Y^2) max |
|---|---|---|---|---|---|
| 0.001 (IOp(9/40=3)) | 0.034 / 0.253 | 0.002 / 0.008 | 0.0012 | 0.04 / 1.2 | 0.0002 |
| 0.1 (default) | 0.249 / 1.258 | 0.088 / 0.280 | 0.032 | 5.3 / 248 | 0.094 |

1. At 0.001 the EDD, Lambda and d_CT are exact for any purpose (EDD <= 0.8 %, d_CT <= 1.2 pm) and the norm is
   complete (>= 0.9998): the completeness warning cannot see what is left.
2. The transition density is not: median 3.4 %, and 13-25 % on every state of pushpull_n6 (7 of the 10 worst
   states). Large molecule = thousands of amplitudes between 1e-4 and 1e-3 (S2: 2824 X, 2474 Y printed with
   IOp(9/40=4), 366 X and 200 Y kept at 0.001), each negligible in weight (c^2 < 1e-6) but adding linearly in
   rhoT. Per case maximum: o2 0.4 %, h2co 1.9 %, ferrocene 2.1 %, acetone 7 %, hcfclbr 9.6 %, pushpull_n1 11 %,
   pushpull_n6 25 %.
3. The reference itself stops at 1e-4: the residual error of IOp(9/40=4) is not measured (the same mechanism
   predicts it smaller, not zero).
Consequence: IOp(9/40=3) is not "every amplitude" for the transition density of a medium or large molecule;
IOp(9/40=4), already recommended by the other texts of the report, is the measured one.

## Point 1: NTO (job 63015, compare_nto.py, analyse_nto.py -> analyse_nto.txt)

Approved by Thomas Cauchy 14/12 ("ok for the tests of point 1"). nto.build_nto_pairs (X + Y, 2 pairs, min weight
0.01) on the same 65 states; overlaps of pair 1 computed in the MO basis of the log.

| truncation | abs d w1 median / max | hole overlap median / min | electron overlap median / min |
|---|---|---|---|
| 0.001 | 0.0003 / 0.0036 | 1.0000 / 1.0000 | 1.0000 / 0.9999 |
| 0.1 (default) | 0.011 / 0.112 | 0.998 / 0.936 | 0.998 / 0.954 |

Excluded from the minima: 3 states whose two pairs have equal weights (ferrocene S7 0.4378/0.4378, S9
0.4363/0.4363, O2 T3 0.5/0.5): degenerate singular values, the pair 1 / pair 2 order and any rotation within
the pair are arbitrary (overlap 0.17 or 0 with pair 1 of the reference; not checked against the subspace).
Conclusion: the NTO follow the 1e-3 threshold (weights quadratic, shapes dominated by the large amplitudes),
like EDD, Lambda, d_CT and the norm; only the transition density needs 1e-4.
