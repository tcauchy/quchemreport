# Test data

Small Gaussian and ORCA outputs used by the tests. The logs are gzipped (`*.log.gz`,
`*.out.gz`) to keep the repository small; `tests/datafiles.py` uncompresses them on demand:

```python
from tests.datafiles import log, geometry
path = log("gaussian/h2co/OPT.log")      # uncompressed copy in a temporary folder
Z, xyz = geometry("phenanthrene")         # geometries/phenanthrene.xyz
```

**Size budget: 20 MB for the whole folder** (raised from 15 MB on 14/12/2026, Thomas Cauchy: the excited-state logs of the acetone and camphor series rerun with every amplitude printed, `IOp(9/40=4)` / `tprint 1e-8`, as the manual advises: the optimizations of excited states print them at every step, +4.6 MB, 15.6 MB then; with room for the next cases) (raised from 10 MB on 12/12/2026, Thomas Cauchy: the acetone series of the tutorial, Gaussian 09 and ORCA 7.0, with the deliberately wrong logs of its checks chapter, +2.5 MB, 11.0 MB then; 3.8 MB on 28/11/2026, after the O2 and HCFClBr series of the snapshot tests; 4.5 MB on 03/12/2026, after the post-SCF and h2co S1 frequency logs; 4.5 MB on 04/12/2026 with the h2co solvent single points, +0.13 MB; 4.7 MB with the h2co logs of finding 1.3, +0.05 MB; 4.8 MB on 06/12/2026 with the solvent and dispersion models that cclib does not read, audit point A1, +0.04 MB; 5.0 MB with the mirror-image and permuted-atom logs of audit point A2, +0.22 MB; 5.2 MB with the biphenyl logs of audit point A3, +0.19 MB; 8.4 MB on 07/12/2026 with the camphor logs (Gaussian and ORCA), +3.4 MB, sum of the file sizes) (raised from 2 MB on 27/11/2026, Thomas Cauchy:
the logs printed with all the excitation amplitudes, the solvent and ECP cases need more; 2.0 MB
then). Use the smallest molecule and basis set that shows the behaviour to test, and avoid
`pop=full` / MO printing on large systems.

## Contents

| Folder | Program | What it covers |
|---|---|---|
| `gaussian/h2o` | Gaussian 09 | H2O examples of the project (OPT, FREQ, TD singlets/triplets, SP±, unrestricted, second basis set, no `pop=full`, ES optimisation, truncated TD) |
| `gaussian/h2co` | Gaussian 09 D.01 | formaldehyde, PBE0/6-31G(d): OPT, FREQ, TD, TD triplets, SP+ / SP− (`SPplus` = cation, `SPminus` = anion), S1 and T1 optimisations (emission), S1 frequencies (type `freq_es`, review finding 1.2): `FREQ_ES1` at the end of `OPT_ES1`, and `OPT_FREQ_ES1` (optimisation + frequencies in one job from the ground-state geometry, the maintainer's practice); the planar S1 geometry is a saddle point (one imaginary frequency, -560 cm-1), kept as such; `TD_full`: TD with all the X and Y amplitudes printed (`IOp(9/40=4)`, transition densities); `SP_SMD`, `SPplus_SMD`, `SPminus_SMD`: neutral, cation and anion in water (SMD) at the `OPT` geometry and orientation (`geom=check`), same keywords as `SPplus` / `SPminus` otherwise (review point "solvent": reference and ions in different media); `OPT_noMO`, `TD_noMO`: the same OPT and TD without `pop=full gfprint` (no MO coefficients, no basis set: no grid, no charge-transfer index; review finding 1.3); `SPplus_permuted`: `SPplus` at the OPT geometry with the atoms in another order (O H C H; Gaussian chooses another standard orientation; audit point A2) |
| `gaussian/hcfclbr` | Gaussian 09 D.01 | chiral HCFClBr, PBE0/6-31G(d): OPT, FREQ, TD singlets, TD triplets, SP+ / SP− (full report of a chiral molecule, snapshot test); `TD_full`: TD 10 singlets with all the X and Y amplitudes (`IOp(9/40=4)`): electric, velocity and magnetic transition dipoles, rotatory strengths in both gauges (earlier job, not in `jobs.txt`); `TD_mirror`: the same TD on the mirror image of the OPT geometry (z → −z, the other enantiomer: same nuclear repulsion energy, rotatory strengths of opposite sign; audit point A2); `TD_permuted`: the same TD at the OPT geometry with the atoms in another order (Br Cl F H C; same orientation as `TD`; audit point A2); `FREQ_permuted`: the same for `FREQ` (vibrational displacements) |
| `gaussian/acetone` | Gaussian 09 D.01 | acetone, PBE0/6-31G(d) `pop=full gfprint`, the series of the manual (inputs in `examples/acetone/gaussian`): `OPT`, `FREQ`, `TD` (10 singlets), `TD_T` (10 triplets), SP+ / SP− (`SPplus` = cation, `SPminus` = anion), S1 and T1 optimizations (`OPT_ES1`, `OPT_ET1`); the excited-state logs with every amplitude printed (`IOp(9/40=4)`, 14/12/2026); deliberately wrong logs for the checks chapter: `TD_B3LYP` (the TD at the `OPT` geometry with another functional: theory check), `SPplus_startgeom` (the cation at the start geometry of `OPT`, not the optimized one: nuclear repulsion check), `OPT_noMO` (`OPT` without `pop=full gfprint`: no orbitals, no basis set) |
| `gaussian/hcn_ts` | Gaussian 09 D.01 | HCN ⇄ HNC transition state, OPT=TS + FREQ (one imaginary frequency) |
| `gaussian/biphenyl` | Gaussian 09 D.01 | biphenyl, PBE0/6-31G(d) (audit point A3): `OPT` (opt freq) twisted minimum, torsion 38.8°, a chiral conformation (1.00 Å from its mirror image), and its `TD` (10 states, rotatory strengths up to 157); `PLANAR`: torsion frozen at 0° (`opt=modredundant`, one imaginary frequency), 8.4e-4 Å from its mirror image, and its `TD_PLANAR`, whose rotatory strengths reach 0.17 although the geometry is achiral within the threshold. The torsion barriers (2.3 and 2.6 kcal/mol, perpendicular log in `validation/revue_complete_20261128/point_A3/biphenyl`) make biphenyl racemic in solution |
| `gaussian/camphor` | Gaussian 09 D.01 | (1R,4R)-camphor, PBE0/6-31G(d) `pop=full gfprint` (audit point E4: the only chiral molecule with an optimized S1, so the only case where the CPL spectrum is drawn): `OPT` (opt freq, one log with two Link1 steps; lowest frequency 106 cm-1), `TD` (10 singlets; S1 n→π* at 289 nm, R(length) = +4.06e-40 cgs), `OPT_ES1` (S1 optimization, 5 states; emission at 413 nm, f = 0.0014, R(length) = +2.12e-40 cgs); `TD` and `OPT_ES1` with every amplitude printed (`IOp(9/40=4)`, 14/12/2026; inputs in `examples/camphor/gaussian`). Start geometry: RDKit ETKDG + MMFF, seed 20261207, CIP labels R,R checked (`validation/audits_20261206/point_E4/camphor_start.xyz`) |
| `gaussian/ch3i` | Gaussian 09 D.01 | CH3I with the LANL2DZ ECP on iodine (46 core electrons); `SP_permuted`: single point at the OPT geometry with the atoms in another order (H I C H H; core electrons, basis set and orbitals to reorder; audit point A2) |
| `gaussian/ch2bri` | Gaussian 09 D.01 | CH2BrI with ECPs, with and without `IOp(3/33=1)` (two layouts of the pseudopotential table) |
| `gaussian/mixed` | Gaussian 09 D.01 | 6-31G(2df) with Cartesian d / spherical f (6D 7F, default) and the reverse (5D 10F) |
| `gaussian/small` | Gaussian 09 D.01 | He, Ne, H2 (s functions only, single-sign orbitals), planar NH3 (saddle point), ROHF O2 triplet |
| `gaussian/o2` | Gaussian 09 D.01 | O2 triplet (open-shell UKS reference), PBE0/6-31G(d): OPT, FREQ (IR-inactive), TD, SP+ / SP−, STAB (stable UKS reference at 1.465 Å) and OPT_ES1_TDA (S1 optimisation with TDA: full TD gives a negative root) |
| `gaussian/ch3i_mep` | Gaussian 09 D.01 | CH3I single points (nosymm) with LANL2DZ (ECP) and DGDZVP (all-electron iodine, 1s energy printed `**********`) |
| `gaussian/ch3x_mep` | Gaussian 09 D.01 | CH3Cl and CH3Br single points (nosymm), PBE0/6-31G(d), all-electron halogens (MEP core correction) |
| `gaussian/dispersion` | Gaussian 09 D.01 | H2O single points, 6-31G(d): B3LYP without dispersion, with GD3 and GD3BJ, and wB97XD / B97D3 (built-in D2 / D3(BJ)); APFD (built-in Petersson-Frisch dispersion: cclib 8cdeef63 read its energy but not its model, audit point A1; read as `pfd` since cclib 1f762ac7) |
| `gaussian/solvent` | Gaussian 09 D.01 | H2O single point in water, SMD, PBE0/6-31G(d), `pop=hirshfeld` (Hirshfeld and CM5 charges); `SP_Onsager`: H2O in water with the Onsager model (`scrf=(dipole,solvent=water,read)`, a0 = 2.0 Å), which cclib does not read (audit point A1: the medium is unknown, not gas phase); `SP_SMD_permuted`: `SP_SMD` with the atoms in another order (H O H, `nosymm`: same orientation; Hirshfeld and CM5 charges; audit point A2) |
| `gaussian/postscf` | Gaussian 09 D.01 | H2O single points, def2-SVP: MP2, B2PLYP, B2PLYP with GD3BJ, CCSD(T), HF (total energy of post-SCF methods, review finding 1.1; HF added 14/12/2026 for audit F-SCI-2; the double-hybrid energy is the line `E2(B2PLYP) = ... E(B2PLYP) = ...`, not `SCF Done`) |
| `orca5/h2o_td` | ORCA 5.0.4 | H2O TD-DFT (frozen: ORCA 5 is no longer installed) |
| `orca6/h2co` | ORCA 6.1 | formaldehyde, PBE0/def2-SVP: OPT+FREQ, TD, TD singlets+triplets, TD with SOC, SP+ / SP− (`SPplus` = cation, `SPminus` = anion), S1 and T1 optimisations, S1 numerical frequencies (review finding 1.2): `FREQ_ES1` at the end of `OPT_ES1`, and `OPT_FREQ_ES1` (optimisation + frequencies in one job from the ground-state geometry); the planar S1 geometry is a saddle point (one imaginary frequency, -490 cm-1), kept as such; `SP_CPCM`, `SPplus_CPCM`, `SPminus_CPCM`: neutral, cation and anion in water (CPCM) at the `OPT_FREQ` geometry and orientation, same keywords as `SPplus` / `SPminus` otherwise (review point "solvent"); `TD_noTDA`: full TD-DFT (`tda false`): ORCA prints the weights of the excitations without their coefficients, which cclib reads as NaN (review finding 1.3) |
| `orca6/h2co_rotated` | ORCA 6.1 | the H2CO cation single point of `orca6/h2co` rotated by 90 degrees about x (ORCA keeps the input orientation): Fukui functions from a single point in another orientation (review finding 1.5) |
| `orca6/nh3_plan` | ORCA 6.1 | planar NH3, OPT+FREQ (one imaginary frequency) |
| `orca6/maxiter` | ORCA 6.1 | H2O optimisation stopped at MaxIter (not converged, but "terminated normally") |
| `orca6/functionals` | ORCA 6.1 | H2O single points: PBE0, B3LYP-D3BJ, B3LYP-D4, ωB97X-D3, ωB97X-V, CAM-B3LYP, B2PLYP, TPSSh |
| `orca6/ch3i` | ORCA 6.1 | CH3I with the def2 ECP on iodine (28 core electrons) |
| `orca6/acetone_soc` | ORCA 6.1 | acetone, T1 optimization with spin-orbit coupling (`dosoc true`): T1 sublevels, phosphorescence (PBE0/def2-SVP) |
| `orca6/hcfclbr` | ORCA 6.1 | chiral HCFClBr, PBE0/def2-SVP: OPT+FREQ, TD, TD triplets, TD with SOC, SP+ / SP− (snapshot test); `TD_tda`: TDA 10 singlets with all the amplitudes (`tprint 1e-6`): velocity and magnetic transition dipoles, rotatory strengths in both gauges (earlier job, not in `jobs.txt`) |
| `orca6/camphor` | ORCA 6.1 | (1R,4R)-camphor, PBE0/def2-SVP, same start geometry as `gaussian/camphor`: `OPT_FREQ` (lowest frequency 106 cm-1), `TD` (10 singlets, TDA, the ORCA default; S1 at 285 nm, R(length) = +4.20e-40 cgs), `OPT_ES1` (S1 optimization from the `OPT_FREQ` geometry; emission at 396 nm, R(length) = +3.11e-40 cgs, but R(velocity) = −3.73e-40 cgs: the two gauges disagree in sign at this geometry; cclib reads the length gauge) |
| `orca6/o2` | ORCA 6.1 | O2 triplet (open-shell UKS reference), PBE0/def2-SVP: OPT+FREQ, TD, SP+ / SP−, S1 optimisation |
| `orca6/solvent` | ORCA 6.1 | H2O single point in water, CPCM, PBE0/def2-SVP, `Hirshfeld` charges; `SP_COSMORS`: openCOSMO-RS in water, which cclib does not read; `SP_DDCOSMO`: keyword `DDCOSMO(water)`, accepted by ORCA 6.1 but computed in the gas phase (same energy as without it) (audit point A1) |
| `orca6/postscf` | ORCA 6.1 | H2O single points, def2-SVP: RI-MP2, B2PLYP, B2PLYP D3BJ, CCSD(T), HF (same purpose as `gaussian/postscf`; HF added 14/12/2026: a log without DFT could not be read, audit F-ENG-1; the D3BJ energy is in FINAL SINGLE POINT ENERGY, not in "MP2 TOTAL ENERGY") |
| `orca7/postscf` | ORCA 7.0.0 | H2O single points, def2-SVP, geometry of `gaussian/postscf`: HF, MP2, RI-MP2, CCSD(T), B2PLYP (audits F-SCI-2 and F-ENG-1, 14/12/2026: ORCA logs without DFT, read with ORCA 7.0; MP2 and RI-MP2 differ by 8.4e-5 hartree, both named MP2 by cclib) |
| `orca7/acetone` | ORCA 7.0.0 | acetone, PBE0/def2-SVP, the series of the tutorial, from the same inputs as the ORCA 6.1 runs of `validation/orca7_20261212` (read identically, `FINDINGS.md` there): `OPT_FREQ`, `TD` (10 singlets, TDA), `TD_T` (singlets and triplets), `TD_SOC` (with spin-orbit coupling), SP+ / SP−, S1 and T1 optimizations (`OPT_ES1`, `OPT_ET1`), T1 optimization with SOC from the `OPT_ET1` geometry (`OPT_ET1_SOC`); the excited-state logs with every amplitude printed (`tprint 1e-8`, 14/12/2026; inputs in `examples/acetone/orca`); deliberately wrong logs for the checks chapter: `TD_B3LYP`, `SPplus_startgeom` (as for Gaussian), `OPT_FREQ_noMO` (`OPT_FREQ` without `Print[P_Basis]` / `Print[P_MOs]`) |
| `geometries` | — | coordinates only, for tests that do not need a log: phenanthrene, and `mol01`-`mol10` (last geometries of real calculations, renamed by number: helicenes, spiro compounds, folded adducts, a cobalt complex, a 408-atom cage...) for the camera views (`tests/test_camera.py`); `butanediol_conformer_a`/`_b`: two distinct MMFF conformers of 1,3-butanediol with the same nuclear repulsion energy within its tolerance, 0.35 Å apart (audit point A2, `tests/test_same_conformer.py`) |
| `mep_reference` | Gaussian 09 D.01 | exact MEP (`cubegen 8 potential=SCF`, fine grid) at 400 random points of the 0.002 a.u. iso-density surface, for `gaussian/h2co/OPT.log`, the two `gaussian/ch3i_mep` logs and the two `gaussian/ch3x_mep` logs (checkpoints of these jobs); `make_mep_reference.py JOB.fchk OUT.txt label` makes them (g09 environment needed) |

All ORCA inputs print the basis set and the MO coefficients (`Print[P_Basis] 2`, `Print[P_MOs] 1`),
which quchemreport needs for the grids (MO, MEP, EDD, NTO).

## Regenerating the logs

Inputs (`.inp`, ORCA `.xyz`) are stored next to the logs, with a `jobs.txt` giving the order of
the jobs (and, for Gaussian, the job whose checkpoint is reused, e.g. `FREQ OPT`):

```bash
tests/data/regenerate.sh gaussian/h2co orca6/functionals
```

The script runs the jobs in a temporary folder with Gaussian 09 (`g09root`, default `/applis`)
and ORCA (`ORCA_BIN`, default `/applis/orca6.1/bin/orca`) and writes back only the gzipped logs.
`gaussian/h2o` (from `examples/`) and `orca5/` have no `jobs.txt` and are not regenerated.
New logs differ from the stored ones only by dates, process numbers and timings.
