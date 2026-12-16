# Point A1 (audit Codex 5.1): unknown medium / dispersion shown as gas phase / none — measurements 06/12/2026

Code: quchemreport 8bcdb51 (/applis), cclib 8cdeef63 (/applis/cclib). Scripts: probe_test_logs.py (tests/data,
read-only), probe.slurm + probe_outputs.py (job 61846, cn02: water single points, g09 D.01 and ORCA 6.1,
inputs/ and outputs/ kept).

## tests/data (116 logs, probe_test_logs.txt)
- No log with a solvent model that cclib does not read. 3 logs have SCRF=Check in a route (hcn_ts/OPT_FREQ,
  small/NH3_plan, h2co/OPT_FREQ_ES1): Gaussian adds it to the chained Freq step, gas phase -> a keyword
  detector must ignore SCRF=Check.
- Dispersion: every model read (GD3, GD3BJ, B97D3, wB97XD, B2PLYP-D3BJ, ORCA D3BJ, D4, wB97X-D3, wB97X-V).

## Probe job 61846
| Case | Program did | cclib | quchemreport shows |
|---|---|---|---|
| G_Dipole SCRF=(Dipole,Solvent=Water,Read) | Onsager, a0 2.0 A, eps 78.36; E = -76.3324892 vs gas -76.3255656 (6.9 mEh, 4.3 kcal/mol) | model None | **none (gas phase)** — wrong |
| O_COSMORS COSMORS(water) | openCOSMO-RS workflow (own level, 3 energies) | model None | **none (gas phase)** — wrong |
| O_DDCOSMO DDCOSMO(water) | keyword silently ignored: E identical to O_gas (-76.276392897806) | model None | none (gas phase) — true, but the input asked for a solvent |
| G_PCM, G_PCM_extiter, G_PCM_generic | IEFPCM | model "PCM (using non-symmetric T matrix)" (g09 D.01 wording, cclib maps only "PCM") | shown verbatim — label only |
| G_IPCM, G_SCIPCM | read | name None | "unnamed solvent (...)" — label only |
| G_CPCM, G_SMD, O_CPCM, O_SMD, O_CPCMC, O_CPCM_eps | read | ok | ok |
| G_APFD | "Petersson-Frisch Dispersion energy= 0.0" | dispersionenergies [0.0], dispersion None (label not mapped) | level "APFD" (name implies the correction) |
| G_B97D, O_D2, O_B973c, O_r2SCAN3c, O_wB97MD4, O_wB97XD3BJ | read | d2/d2/d3bj/d4/d4/d3bj | ok |
| G_GD2 (PBE1PBE + GD2), O_B3LYPNL | input error of the program (no S6 for PBE0 in g09; ORCA keyword unknown) | — | not relevant |
Note: probe column "level" is None for ORCA because cclib has no functional for ORCA; quchemreport reads it
elsewhere (_orca_functional) — not a finding.

## Conclusion
- Solvent: confirmed (2 real cases, Onsager in Gaussian, openCOSMO-RS in ORCA). The input echo that cclib
  already stores (metadata keywords: Gaussian routes, ORCA "!" keywords; ORCA input_file_contents for %cpcm)
  tells "asked for a solvent" without reading the log directly.
- Dispersion: not confirmed as a risk with these programs; only gap = dispersion energy read with an unmapped
  model (Petersson-Frisch), harmless today because the functional name carries it.
