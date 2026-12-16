# F-SCI-3 commit 5 [presentation] (Tamm-Dancoff paragraph, manual exception): expected snapshot differences

Written 15/12/2026 before any check, against the snapshots of commit 4 regenerated.

- camphor_orca: report.tex (and camphor_orca_full_report.tex) gains one paragraph in the EXCITED STATES section,
  after the absorption/CD spectra: "The excited states of TD.out, OPT\_ES1.out were computed with the
  Tamm{-}Dancoff approximation, ... keep the TDA log for them." (TD.out: CD drawn; OPT_ES1.out: CPL drawn).
- hcfclbr_orca: the same paragraph with "TD\_SOC.out" only, after its CD spectrum.
- camphor_g09, hcfclbr_g09 (TD-DFT) and the achiral cases (no CD/CPL drawn): nothing.
- No value, picture, text file or results.json change in any case.

## Check result (job 63373; read 15/12/2026)
As predicted. camphor_orca: the paragraph naming TD.out and OPT\_ES1.out, right after the CD spectrum figure of
the EXCITED STATES section; hcfclbr_orca: the same with TD\_SOC.out only. No value, picture, text file or
results.json difference; the 10 other cases identical. Fast 63374 = 700 passed.
