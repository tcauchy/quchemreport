# Tests

```bash
tests/run_tests.sh          # fast tests (parser, quality checks, computations)
tests/run_tests.sh all      # + full report runs (marked slow, several minutes)
tests/run_tests.sh -k ecp   # any pytest argument
```

The script uses the conda environment and the cclib of the lab machine (`QUCHEMREPORT_PYTHON`,
`CCLIB_PATH` to change them), 4 OpenMP threads, and `xvfb-run` for the Mayavi images.

- Test logs: `tests/data` (gzipped, size budget 10 MB, see `tests/data/README.md`), read with
  `tests.datafiles.log("gaussian/h2co/OPT.log")`.
- A known defect gets its test first, marked `@pytest.mark.xfail(strict=True, reason=...)`; the
  fix removes the mark (strict: a test that starts passing without removing the mark fails).
- Full report runs are marked `@pytest.mark.slow`.
- **Snapshot tests** (`tests/test_snapshots.py`, slow): full reports compared exactly with a
  stored reference (`tests/snapshots/<case>/`: every number passed between the stages, the
  LaTeX source, the sha256 of the pictures, spectra and POV-Ray scenes, and the versions of the
  environment). They are the check of a `[refactor]` (CONTRIBUTING.md section 1.3). The cases and
  why each exists are in `tests/snapshot.py` (`CASES`). With another environment (other library
  versions, another cclib) the test is skipped and says which versions differ. After an approved
  change of the results, regenerate in a separate commit:
  `tests/run_tests.sh --snapshots-regenerate [case ...]`.
- **Another machine** (portable mode, 11/12/2026): another CPU or system gives the same results up to
  rounding, which the exact comparison reports. `QUCHEMREPORT_SNAPSHOT_MODE=portable tests/run_tests.sh all
  -k snapshot` compares the numbers within 1e-9 of the scale of each quantity and the pictures with at most
  2 % of their pixels differing (measurements and reasons in `tests/snapshot.py`). The reference pictures
  live on the branch `snapshot-pictures` (one commit, replaced at each regeneration): get them with
  `tests/snapshot_pictures.sh fetch`; without them the pictures are not compared and the test warns.
  Libraries built on that machine (QMCkl, TREXIO) have other hashes: list those keys in
  `QUCHEMREPORT_SNAPSHOT_IGNORE_ENV` (e.g. `libqmckl_sha256,libtrexio_sha256`).
- **After a regeneration**, the reference pictures are in `tests/snapshot_pictures`: `tests/snapshot_pictures.sh
  commit` checks them against `files.json` and makes the single commit of the branch; publishing it is a
  force push of that branch only, with the maintainer's approval (CLAUDE.md rule 9).

## Cases and features

Which report run goes through which feature, measured with coverage on 28/11/2026 (code
37f417d; study and tools: `studies/2026-11-28-review/references/README.md`). A change
lists the features it touches and shows that a case below goes through them; otherwise a case
is added first, with the old code (CONTRIBUTING.md, section 1.3).

Cases: **AZ** azulene g09; **AcG** acetone g09; **AcO** acetone ORCA 6.1 (CPCM, SOC); **AcP**
acetone g09 with POV-Ray (these four are the reference reports, outside the repository); slow
tests (tests/data): **HG** / **HO** H2CO g09 / ORCA; **nA** TD without amplitudes; **nR** TD
without rotatory strengths; **oN** ORCA NTO; **oS** ORCA singlet/triplet EDD names; **tN**
triplet NTO; **mx** mixed 6D/7F basis; **eG** / **eO** CH3I with ECP g09 / ORCA; snapshot tests
(added on 28/11/2026 for the features no report went through): **sOG** / **sOO** O2 triplet
g09 / ORCA; **sCG** / **sCO** HCFClBr g09 / ORCA; **sSI** / **sTX** H2CO g09 in `si` / `text`;
**sTS** HCN transition state; **sPV** H2CO with POV-Ray; **sAO** acetone ORCA, emission and
phosphorescence (added on 29/11/2026); **sMG** / **sMO** (1R,4R)-camphor g09 / ORCA, CPL (added on
07/12/2026); **sNT** H2CO g09, NTO pictures of singlets and triplets (added on 09/12/2026, audit point E1).

| Feature | Report runs that go through it |
|---|---|
| Gaussian logs (opt, freq, td, sp) | AZ AcG AcP HG nA nR tN mx eG sOG sCG sSI sTX sTS sPV sMG sNT |
| Gaussian: optimized excited states (opt_es) | AcG AcP HG sOG sSI sTX sMG |
| ORCA logs (opt+freq, td, sp, opt_es) | AcO HO oN oS eO sOO sCO sAO sMO |
| ORCA spin-orbit coupling, Jablonski, phosphorescence | AcO sCO (no phosphorescence: no T1 optimization) sAO (phosphorescence) |
| Effective core potentials (MEP, density) | eG eO |
| Mixed spherical/Cartesian basis | mx |
| MO pictures and diagram, closed shell | all |
| MO diagram alpha/beta, open-shell reference; <S2> column | sOG sOO |
| MEP map, extrema table, rings | AZ AcG AcO AcP HG HO eG eO |
| MEP with two views; MEP without extremum | sCG / **none** |
| Fukui functions, dual descriptor, CDFT indices | AZ AcG AcO AcP HG HO |
| EDD, transition densities, transition dipoles | AZ AcG AcO AcP HG HO nR oN oS tN mx |
| NTO pictures | AZ AcG AcO AcP oN tN sNT |
| Emission: EDD of the optimized state | AcG AcO AcP HG HO sAO sMG sMO |
| Emission spectrum (non-zero f of the optimized S1) | AcO sAO sMG sMO (H2CO and O2: f = 0, emission skipped) |
| CD spectrum of a chiral molecule; CPL | sCG sCO (and AcO, achiral taken as chiral, journal 1.14); CPL: sMG sMO (camphor); CPL skipped for an achiral molecule: sAO (geometric chirality, audit point A3) |
| State selection `relevant` / `dominant_only` / `all_states` | AcG AcP / AcO / AZ and the slow tests |
| Renderer VTK / POV-Ray | all but AcP, sPV / AcP sPV |
| Verbosity `full` / `si` / `text` | all others / sSI / sTX |
| `camera_views: 2`, `spectrum_axis` nm / eV, `spectrum_range`, `colors`, `specular` | sCG (2 views, nm, range), sCO (eV, colours, specular 0.2); `camera_views: 1` and `if_exists`: unit tests only |
| Excited states in a solvent: regimes, `td_es`, cLR and external iteration, `sp_es` (also in a Link1 file) | **none**: unit tests only (`tests/test_relaxed_states.py`, `gaussian/butadiene_water`, `gaussian/acetaldehyde_ethanol`, `orca7/butadiene_water`) |
| Imaginary frequency (transition state) | sTS |
| Additional molecule representation (other bond topology) | **none** |
| IR text: no IR-active vibration / none above the threshold | sOG sOO / **none** |
