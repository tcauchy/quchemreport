# Plan: completeness of the printed amplitudes with the de-excitations Y (revision of the decision of 08/12)

Decision of Thomas Cauchy, 10/12/2026: "use X^2 - Y^2 when Y is printed, and add the note".
Data: studies/2026-12-08-amplitude-completeness (100 states; with every amplitude printed,
sum X^2 - sum Y^2 = 0.9995-1.0000; Gaussian full TD-DFT: 4 of the 33 states called complete miss
more than 0.01 of X weight, rhoT error up to 0.79).

1. [science] excited_states.amplitude_norm: sum X^2 - sum Y^2 over the printed amplitudes of the state
   (Y = scanlog.split_deexcitations; none printed: sum X^2 as now, TDA exactly). Full TD-DFT is
   normalized as sum (X^2 - Y^2) = 1: subtracting the printed Y removes their part of the overestimate.
   The warning, section_status and the JSON (renamed "amplitude_norm_printed", with its definition)
   follow; the NTO "complete" flag uses the same definition (one criterion). Test on the real log
   gaussian/h2co/TD_full (every amplitude: 1.0000 for every state, against 1.0020-1.0155 for sum X^2).
   Expected changes: only the states whose log prints some Y (to list before the run from the 12 cases).
2. [presentation] note in the computational details, beside the printing cutoff of a full TD-DFT log
   (Gaussian route without TDA; ORCA tda false) printing no Y: "de-excitations Y not printed: the sum of
   the squared X can exceed 1 and overstate the completeness". Needs to read TDA from the input, as the
   printing cutoff is read (data_enrichment.excited_states.checked_print_cutoff).
3. docs/decisions/2026-12-08-amplitude-threshold.md: the revision, with the numbers above.

## Addition approved 10/12/2026 (option B of Thomas Cauchy)
4. [presentation] For a full TD-DFT log printing no de-excitation Y: status "approximate" (B3) for the
   transition densities, their dipole pictures and the NTO, with the reason; and in the caption of the
   transition density pictures, Thomas's wording: "Y not printed: approximate shapes; for more resilient
   results print in Gaussian every amplitude with IOp(9/40=3)". Measured (08/12 study, 65 Gaussian
   states): rhoT error from the missing Y alone median 0.10; Lambda |dLambda| <= 0.020 and EDD <= 3 %
   barely depend on Y; spectra, f, R, g and the dipole arrow come from the log.
