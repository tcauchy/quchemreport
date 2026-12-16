# F-SCI-1 probe: what the report has to compare the basis set (14/12/2026)

Approved by Thomas Cauchy ("go on, test point 3"), read only. probe_basis.py (job 63061 after a path fix) on
every log of tests/data, each step, frozen checkout 79e51fa: probe_basis.tsv (160 steps read; 4 logs not
readable, known: H2O_OPT_ES "****" overflow, ORCA CCSD_T / RI_MP2 / SP_COSMORS = F-ENG-1).

- Name (cclib metadata basis_set): read for 158 of 160 steps. Gaussian gives its own canonical name
  ("6-31G(d)", "SVP", "def2SVP", "LANL2DZ", "DGDZVP", "6-31G(2df)"); ORCA the keyword of the input
  ("def2-SVP", "6-311+G(2d,p)"). Missing: gaussian/ch2bri/CH2BrI_iop and CH2BrI_pseudoread (Gen / pseudo=read).
- Number of basis functions (basis_set_size): read for every step.
- Printed basis set (gbasis -> basis_set_md5, what check_theory compares today): absent for 24 steps (Gaussian
  without gfprint: biphenyl, dispersion/*, solvent/*, *_noMO, o2/STAB...; ORCA without Print[P_Basis]: maxiter,
  solvent, OPT_FREQ_noMO; CH2BrI_pseudoread).
- Two holes of the current check, confirmed on real logs:
  1. the audit case: H2O_OPT_basis2 (SVP, 24 functions, printed) with dispersion/B3LYP (6-31G(d), 19, not
     printed): passes today; name and size both differ;
  2. 5D/6D: gaussian/mixed SP_5D10F (62 functions) and OPT_6D7F / TD_6D7F (60) have the SAME basis_set_md5
     (cclib's gbasis does not record pure / Cartesian functions) and the same name: a 5D log mixed with 6D logs
     passes today, although its orbitals, energies and grids are those of another basis.
- For one molecule (the report checks one formula; ions have the same atoms) one basis set gives one number of
  functions in every log of the probe (no other size mismatch within a formula and name).
- 14/12 Thomas, F-SCI-1 rule 3: basis names (lower case, missing ignored) compared ONLY when at least one of the logs does not print its basis set; when both print it, md5 + number of functions decide (ORCA gives the typed keyword: 6-31G* vs 6-31G(d) would be a false stop). Rules 1 (number of functions) and 2 (printed basis md5) unchanged. F-SCI-1 after TDA/ORCA + tests/data + manual + push.
