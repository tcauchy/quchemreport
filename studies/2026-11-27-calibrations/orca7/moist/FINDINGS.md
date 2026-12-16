# ORCA 7.0 MOIST solvation: what cclib and QuChemReport read (12/12/2026)

Water, PBE0/def2-SVP single points, ORCA 7.0.0 (job 62827, cn01), five inputs (`*.inp`), read by
`read_moist.py` with the cclib of /applis (fork, tag quchemreport-2026-12-06) and QuChemReport e718704+.

MOIST (new in ORCA 7.0, "Modular and Open-source Implicit Solvation Toolkit") is switched on by
MOIST, FASTMOIST, VERYFASTMOIST, GSOLV or SOLVENT(name), by a MOIST-only option (e.g. a cavity
keyword such as SVDW-DROP, IEFPCM) or a %moist block; plain CPCM(water) still runs the native CPCM
(ORCA 7.0 manual, section 2.14, https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/solvationmodels.html).

| Input | Model run (header "MOIST SOLVATION MODEL") | E - E(gas) (kcal/mol) | cclib solvent_model | Medium shown by QuChemReport |
|---|---|---:|---|---|
| `! PBE0 def2-SVP` | none | 0 | None | none (gas phase): right |
| `CPCM(water)` | native CPCM | -5.95 | CPCM, water, eps 80.151 | water (CPCM, dielectric constant 80.15): right |
| `CPCM(water) SVDW-DROP` | MOIST | -5.81 | None | unknown (the input asks for CPCM(water), model not read): warning, acceptable |
| `IEFPCM SOLVENT(water)` | MOIST | -5.77 | None | **none (gas phase): WRONG** |
| `%moist PCMType iefpcm, Name "water"` | MOIST | -5.77 | None | **none (gas phase): WRONG** |

## Finding (scientific error risk, not fixed)

With ORCA 7.0, a calculation in water through MOIST (keywords IEFPCM / SOLVENT(...) / MOIST / GSOLV /
FASTMOIST / VERYFASTMOIST, or a %moist block) is reported as **gas phase**, without warning, although
its energy includes the solvation (-5.8 kcal/mol for water here). Same class of error as audit point
A1 (06/12/2026, Onsager and COSMO-RS shown as gas phase). Consequences: wrong medium in the report; the
solvent check (checks.solvent) would accept a MOIST log mixed with gas-phase logs as "all gas phase"
(CDFT indices and Fukui functions then mix media, docs/decisions/2026-12-04-solvent-consistency.md).

Cause: cclib (fork) reads the native CPCM/SMD blocks only; QuChemReport's fallback
(scanlog.solvation_request: ORCA_SOLVATION_KEYWORDS = cpcm, smd, cosmo, ddcosmo, alpb;
ORCA_SOLVATION_BLOCK = %cpcm, %cosmors) does not know the MOIST keywords nor the %moist block.

Possible fixes, for Thomas to decide (one point at a time):
1. QuChemReport `[science]`: add the MOIST keywords and the %moist block to the fallback, so that
   these logs are shown as "unknown (the input asks for ..., model not read)" with the A1 warning
   (failing-then-passing test: these logs, gzipped, in tests/data/orca7/moist).
2. cclib upstream: read the MOIST block (model, cavity, solvent, dielectric constant), then the medium
   is shown properly. Logs to attach to the PR: these five.

## Fix chosen by Thomas (12/12/2026): option 2, cclib

cclib commit "Parse the MOIST implicit solvation model of ORCA 7.0": 5f593edf on branch orca-moist
(~/cclib_pr_20261123, from upstream master f372c13e, for the upstream PR) and 8b129166 on
dev-moist-20261212 (~/cclib_dev_td_20261127, integration branch, for /applis). Test logs: `cclib_data/`
(water HF/STO-3G in toluene, one per way of asking for MOIST, GOSTSHYP and COSMO included). With it,
QuChemReport shows water (CPCM | IEFPCM, dielectric constant 78.36) for the three MOIST logs above,
unchanged for gas.out and cpcm_native.out. NOT pushed, NOT installed yet.
