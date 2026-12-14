# Level of theory of logs without a functional

- Date: 2026-12-14
- Status: accepted
- Kind: science (see CONTRIBUTING.md)
- Code: `utility_services.log_data.level_of_theory`, `quality_check_engine.conformity.check_theory`,
  `parser_engine.scanlog.process_logfile`
- Study: probe of the post-SCF logs, `validation/audits_20261206/point_postscf` (not in the repository:
  `FINDINGS.md`, `sweep_level_of_theory.txt`); tests `tests/test_level_of_theory.py`, `tests/test_total_energy.py`

## Problem

`check_theory` compared the functional (with its dispersion correction). Every log without a functional got
the same label, so that HF, MP2 and CCSD(T) logs passed together (audit of 11/12/2026, F-SCI-2), and the
ionization potential or electron affinity could be differences between two methods (MP2 -76.1621 and CCSD(T)
-76.1747 hartree for H2O def2-SVP). cclib reads the methods of every log tried (`metadata["methods"]`: Gaussian
`HF, MP2`, `... CCSD-T`; ORCA `HF, CCSD, CCSD(T)`; double hybrids `DFT, MP2`), and QuChemReport stored the last
one without comparing it.

## Decision (Thomas Cauchy, 14/12/2026)

- The level of theory compared is the functional with its dispersion correction when the log has one (double
  hybrids included), otherwise the last method that cclib reads (the target method), with the dispersion
  correction if any.
- MP2 and RI-MP2 are not told apart: cclib names both MP2 (8.4e-5 hartree apart on H2O def2-SVP with ORCA 7.0).
  RI, RIJCOSX and the integration grid are to be shown in the computational details when read (separate point),
  not compared.
- A log whose level of theory is not read (no functional and no method, or "DFT" without its functional) cannot
  be checked against the others. What matters is not to mix heterogeneous data, so: alone in the YAML file (its
  steps included) it gives a report, with a warning; among other log files it is left out, with a warning; as the
  reference among other log files the report stops (leaving every other file out would silently drop most of what
  was asked), and the message proposes a report of this file alone or another reference.

- A log without any SCF energy is not the output of an electronic-structure calculation: alone or as the reference
  the report stops; among other log files it is left out, with a warning. Found the same day: the openCOSMO-RS
  output of ORCA 6.1 (`orca6/solvent/SP_COSMORS.out`) writes its calculations to other files, and cclib reads in
  it neither energy nor method, only the coordinates of the solvent (H2 for water: a coordinate block without
  the dashed line loses its first atom, to fix in cclib); the rule above alone would have made a report of H2.

In `tests/data` only `SP_COSMORS.out` has neither energy nor level of theory; its reading stopped until the same
day (F-ENG-1).

## When to reconsider

- Methods that cclib names the same although they differ (RI-MP2 and MP2, frozen core, local correlation such as
  DLPNO): to be shown when cclib reads them.
- Programs whose method names change between versions: the comparison is within one program and one version range.
