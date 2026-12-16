# F-SCI-2 / F-ENG-1 probe: what cclib reads for wavefunction methods (14/12/2026)

Approved by Thomas Cauchy ("Let us work on F-SCI-2 + F-ENG-1, then F-ENG-2"). Read only for QuChemReport (code
ab30d67 installed; master 888d2ab, no change in the parser since). probe_postscf.py -> probe_postscf.txt
(tests/data/gaussian/postscf, orca6/postscf, plus gaussian/h2co TD and orca7/acetone TD as DFT references).

## Facts (part 1: logs of tests/data)

| log | cclib methods | cclib functional | cclib keywords (ORCA) | scanlog |
|---|---|---|---|---|
| G09 MP2 | HF, MP2 | None | - | functional None, last_theory MP2, total -76.16213 |
| G09 CCSD(T) | HF, MP2, MP3, MP4, CCSD x8, CCSD-T | None | - | functional None, last_theory CCSD-T, total -76.17472 |
| G09 B2PLYP (+GD3BJ) | DFT, MP2 | B2PLYP | - | functional B2PLYP (d3bj), last_theory MP2 |
| ORCA 6.1 B2PLYP (+D3BJ) | DFT, MP2 | None (scanlog reads it in the log) | B2PLYP, (D3BJ), def2-SVP, def2-SVP/C | functional "B2PLYP (Exchange B88 ...)", last_theory MP2 |
| ORCA 6.1 RI-MP2 | HF, MP2 | None | RI-MP2, def2-SVP, def2-SVP/C | FAILS: pydantic ValidationError (functional = None) |
| ORCA 6.1 CCSD(T) | HF, CCSD, CCSD(T) | None | CCSD(T), def2-SVP | FAILS: same |
| G09 / ORCA 7.0 DFT TD | DFT | PBE1PBE / None | PBE0, def2-SVP | functional read, last_theory DFT |

1. cclib reads the methods of every log (metadata "methods"); within one program the names are stable (Gaussian
   "CCSD-T", ORCA "CCSD(T)": a report is one program). The last method is the target one (Gaussian CCSD(T) also
   lists the by-products MP3, MP4).
2. check_theory compares functional_label(functional, dispersion) only; every log without a functional gets
   "ERROR reading functionals": G09 MP2 + G09 CCSD(T) pass (audit F-SCI-2, confirmed). A DFT log with an MP2 log
   stops (labels differ), with a message naming "functional not found in the log".
3. F-ENG-1 confirmed: scanlog.logfile_to_obj assigns _orca_functional(...) = None to a field declared `str = None`
   with validate_assignment (log_data.py:118): ValidationError; the user reads "Reading of ... failed in cclib".
4. RI is not visible in the methods: ORCA RI-MP2 and MP2 both give "MP2"; only the keywords say "RI-MP2" (and the
   auxiliary basis def2-SVP/C). Frozen core, density fitting of DFT (RIJCOSX) are not compared either (audit:
   lower priority).
5. cclib error found (upstream): in the ORCA 6.1 CCSD(T) log, mpenergies holds the MP2 CORRELATION energy
   (-0.201156 Eh = -5.4737 eV, line "E(MP2) ... -0.201156005") instead of the MP2 total energy (-76.162131164,
   "Initial E(tot)"). The CCSD(T) energy (ccenergies) is right (-76.174719647). To check whether QuChemReport uses
   mpenergies for that log once it is readable (scanlog._total_energy).
6. Report: "Computational method" row = last_theory ("MP2" for a double hybrid, "CCSD-T"), "Functional" row =
   functional_label or None.

## Part 2 (job 63103, calcs/): HF with G09, ORCA 6.1 and 7.0; ORCA 7.0 MP2, RI-MP2, CCSD(T), B2PLYP
Job 63103 (cn03): every job ended normally. probe_postscf_part2.txt:

| log | cclib methods | keywords | scanlog |
|---|---|---|---|
| G09 HF | HF | - | functional None, last_theory HF, total -75.96098 |
| ORCA 6.1 HF, ORCA 7.0 HF | HF | HF, def2-SVP | FAILS (ValidationError): F-ENG-1 covers EVERY ORCA log without DFT, HF included |
| ORCA 7.0 MP2 / RI-MP2 | HF, MP2 | MP2 / RI-MP2, def2-SVP/C | FAILS; energies -2072.477077 / -2072.474788 eV: RI - exact = +8.4e-5 Eh (0.05 kcal/mol, H2O) |
| ORCA 7.0 CCSD(T) | HF, CCSD, CCSD(T) | CCSD(T) | FAILS; same cclib mpenergies error as ORCA 6.1 (-5.4737 eV = MP2 correlation) |
| ORCA 7.0 B2PLYP | DFT, MP2 | B2PLYP, def2-SVP/C | read (functional from the log), last_theory MP2 |

7. HF energies agree across programs (G09, ORCA 6.1, 7.0: -2067.00334 eV within 3e-7 eV).
8. The cclib mpenergies error does not reach the report: scanlog._total_energy takes ccenergies first (CCSD(T)
   total right). It stays a cclib error to fix upstream (separate point).
