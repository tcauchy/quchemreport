# D3: tolerance of "equivalent" ground-state candidates (study, 20/12/2026)

Question (docs/decisions/2026-12-20-reference-roles.md, decision D3): two ground-state logs eligible for the same role (energy zero,
ZPE) are equivalent when their values agree within a tolerance; otherwise the value is refused unless one is
flagged (D2, approved). Which tolerance?

## 1. Inventory of tests/data (`inventory.py`, `pairs.tsv`)

Every step of every log of `tests/data/{gaussian,orca6,orca7}/*` parsed by quchemreport (cclib 069c4e16);
pairs of one folder with the same charge, multiplicity, medium, functional + dispersion and basis size, and
nuclear repulsion energies within the conformer tolerance (5e-6 relative): 234 pairs. Kept: both logs at the
ground-state geometry (names without ES/ET), both with an SCF total: 149 pairs. One log not parsed
(`gaussian/h2o/H2O_OPT_ES.log`, overflowed field "****", an excited-state optimization: not a candidate).

| abs(dE SCF) (Eh) | Gaussian 09 | ORCA 6.1 | ORCA 7.0 |
|---|---:|---:|---:|
| 0 (to the printed digit) | 101 | 9 | 5 |
| < 1e-8 | 2 | 0 | 6 |
| 1e-6 to 1e-5 | 0 | 3 | 0 |
| 1e-5 to 1e-4 | 0 | 6 | 11 |
| >= 1e-4 | 6 | 0 | 0 |

- **Same kind of job: identical.** Gaussian OPT, FREQ, TD, SP at one geometry (`geom=check`), ORCA single
  points among themselves (FREQ, TD, TD_SOC, TD_T of one folder): 0 or < 1e-8 Eh.
- **ORCA, optimization against single-point jobs: 5.1e-6 to 7.3e-5 Eh (0.14 to 1.98 meV), every folder.**
  h2co 6.1: 7.27e-5 (1.98 meV); acetone 7.0: 5.06e-5 (1.38 meV); camphor 6.1: 4.21e-5 (1.15 meV);
  butadiene_water 7.0: 1.54e-5; o2 6.1: 1.33e-5; hcfclbr 6.1: 5.1e-6. The geometry is the same at the
  precision of the inventory (dNRE = 0 there, coordinates rounded to 5 decimals: the single points read the
  optimized geometry). ORCA 7 acetone FREQ.out was started from retyped coordinates: its printed nuclear
  repulsion (119.47707739173556 Eh, FREQ.out:695) is 1.78e-5 Eh (1.5e-7 relative) from that of OPT_FREQ.out
  (119.47709516006201 Eh, :6103), while TD.out, at the optimized geometry (119.47709516006205 Eh, :871), has the
  same final COSX correction as FREQ.out (-7.1952e-5 against -7.1951e-5 Eh, OPT_FREQ -2.1391e-5): the gap comes
  with the settings of the single point, not with the geometry.
- **Gaussian >= 1e-4 Eh: not the same calculation.**
  - `postscf/HF_plus` (UHF) against `ROHF_plus`: 4.58e-3 Eh (125 meV). Same "method" for the theory check
    by decision of 17/12/2026 (an open-shell ion is UHF or ROHF): two cation candidates of point 3 (ion
    choice), not of a reference role.
  - `acetaldehyde_ethanol/TD_EI` against the ground-state logs: 8.92e-4 Eh (24 meV). The last "SCF Done" of an
    external-iteration job (4 of them) is the ground state in the reaction field of the excited state, not
    the equilibrium ground state. TD_EI is type td: not a candidate of E or Z. To keep in mind for point 4:
    its "SCF energy" must never be used as the ground-state energy.
- **ZPE**: ORCA 7 acetone OPT_FREQ against FREQ 4.06e-6 Eh (0.11 meV), same scale factor; the 0.97/1.00 pairs
  (2.5e-3 Eh) are already refused by the scale-factor rule.

## 2. The ORCA optimization/single-point difference

ORCA 7 acetone, OPT_FREQ.out (final energy evaluation at the stationary point) against FREQ.out (same
geometry within 1.5e-7 in nuclear repulsion, section 1; same grid: GRIDX 3 with 26428 points in both):
- SCF energy before the final COSX integration: -192.786400953 and -192.786400961 Eh (8e-9 apart);
- "Exchange energy change after final integration": -2.1391e-5 and -7.1951e-5 Eh, whose difference is the
  whole 5.06e-5 Eh;
- settings that differ: TolE 1e-8 / 1e-6, Thresh 2.5e-11 / 1e-10, TCut 2.5e-12 / 1e-11, basis-function
  cutoff BFCut 1e-11 / 1e-10 (OPT_FREQ.out:5914, FREQ.out:489; the optimization runs with TightSCF-like
  settings, the single point with NormalSCF).

The 8e-9 agreement before the correction is that of this pair (and of ORCA 6 HCFClBr OPT_FREQ / TD). In the
other ORCA folders, once the two printed corrections are subtracted, up to 1.25e-7 Eh is left (ORCA 6 h2co
OPT_FREQ / TD; camphor 1.04e-7; Codex review of 20/12/2026): the final correction is most of the gap in every
folder, not all of it.

Job 65129 (`orca_sp/`, 20/12/2026, node cn02): single points at the same geometry with the settings of ORCA 7.0
(final energy; "Exchange energy change after final integration"; same grid, GRIDX 3 with 26428 points, in all
of them):

| Job | SCF settings | Final COSX correction (Eh) | Final energy (Eh) |
|---|---|---:|---:|
| SP_normal | NormalSCF (TolE 1e-6, Thresh 1e-10, BFCut 1e-10) | -7.1951e-5 | -192.786472912 (= FREQ.out) |
| SP_tight | TightSCF (TolE 1e-8, Thresh 2.5e-11, BFCut 1e-11) | +5.002e-6 | -192.786395952 |
| SP_verytight | VeryTightSCF (TolE 1e-9, Thresh 1e-12, BFCut 1e-12) | -1.0110e-5 | -192.786411071 |
| OPT_FREQ.out, final evaluation | optimization (TolE 1e-8, Thresh 2.5e-11, BFCut 1e-11, orbitals read) | -2.1391e-5 | -192.786422344 |

Before the final correction the four energies agree to 1e-8 hartree. The correction does not follow the
tightness of the settings: it moves by up to 7.7e-5 hartree at a fixed geometry and grid, and the single point
with TightSCF does not reproduce the final energy of the optimization (2.6e-5 apart). It behaves as numerical
noise of the final COSX integration; two ORCA logs with different SCF settings are therefore not interchangeable at
the meV level, whichever setting is "better". Which input moves it (TolE, Thresh and TCut change together in these
presets, and so does BFCut (lines 428 to 487 of the outputs); the optimization also starts from other orbitals)
is to be confirmed: SP_normal_thresh and
SP_tight_thresh_normal, meant to cross the thresholds, stopped at the input (Thresh and TCut belong to the %scf
block, not %method) and were not rerun, since the four jobs above settle the tolerance.

## 3. Consequences for the tolerance

- Two candidates of the same kind of job, run with the same settings, agree below 1e-8 Eh. Differences from
  5e-6 Eh up come with different SCF settings (in ORCA, through the noise of the final COSX integration,
  section 2) and reach the third decimal of an energy in eV (0.001 eV = 3.7e-5 Eh).
- A tolerance of **1e-6 Eh** (0.027 meV) sits two decades above the first group and five times below the
  smallest difference of settings: it accepts OPT + FREQ + TD of Gaussian and refuses ORCA OPT_FREQ + FREQ
  unless one is flagged, as candidates of Z and N since 20/12/2026 (both are of type opt or freq). For E, chosen
  this way since 20/12/2026, only optimizations are candidates (D1): FREQ.out is not one.
- Any tolerance from 1e-7 to 5e-6 Eh splits the observed SCF pairs the same way. Not the zero-point energies:
  of the 8 pairs with a zero-point energy on both sides, the ORCA 7 acetone OPT_FREQ / FREQ pair (rows 207-208
  of `pairs.tsv`, same scale factor, 4.06e-6 Eh) is refused at 1e-6 and would be accepted from 4.1e-6
  (corrected 20/12/2026, Codex review).

## 4. A side finding (for its own point, not part of D3)

The 0.14 to 1.98 meV of section 1 are measured between logs of the same charge (the neutral optimization against
neutral single points). They suggest, without measuring it, a difference of that size in an ionization energy or
electron affinity of ORCA computed as a single point of the ion minus the optimization of the neutral molecule: role N
does this when the reference is the only neutral log in the medium of the ion (with another neutral log in that
medium, N takes the equivalent one or refuses both, D2). The vertical energies of a TD job are internally
consistent. The adiabatic energy subtracts the energy zero (role E) from an optimization of the excited state; until role E
was chosen among optimizations (20/12/2026), a frequency job marked as reference mixed settings: ORCA 7 acetone S1, 4.018976 eV with
OPT_FREQ, 4.020352 eV with FREQ marked (5.06e-5 Eh, Codex review of 20/12/2026). To size and present separately.

## 5. Reproduce

- Inputs: the logs of `tests/data` (tracked in git) at commit 284d68d, parsed with the cclib installed on
  20/12/2026 (069c4e16). `inventory.py` reads every `*.log.gz` and `*.out.gz` of `tests/data/{gaussian,orca6,orca7}/*/`:
  run it in a checkout without untracked files there. `pairs.tsv` lists the paired steps only (a log that did not
  parse, such as a failed one, has no row).
- `orca_sp/`: inputs, job script (job 65129, ORCA 7.0 on cn02) and the summary of each job (`*.summary.txt`:
  settings, BFCut excepted, and energies; the full outputs stay in the maintainer's validation copy). The script
  works in the folder named on its `cd` line: change it before running elsewhere. In `d3_orca_sp-65129.out` the
  two lines that end with a tab are the jobs SP_normal_thresh and SP_tight_thresh_normal, with no final energy:
  they stopped at the input (Thresh and TCut put in `%method`, which refuses them) and were not rerun.
- `inventory.py OUT.tsv` (command in its docstring) lists the 234 pairs of `pairs.tsv`.
- The 149 ground-state pairs of section 1 (both logs at the ground-state geometry, an SCF energy on both sides):
  `awk -F '\t' 'NR>1 && ($2 $3) !~ /ES|ET/ && $8!=""' pairs.tsv`; the 8 with a zero-point energy on both sides
  add `&& $10!=""`. The scale factors are not in the table: read them in the logs (`Scaling factor for
  frequencies` in ORCA, `Freq=ReadIsotopes` and its factor in Gaussian).
