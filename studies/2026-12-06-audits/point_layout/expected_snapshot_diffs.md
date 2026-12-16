# Expected snapshot differences, layout point (each written BEFORE its run)

## a570f1b [presentation] text removed (written 10/12/2026)
Against the snapshots of a570f1b itself (h2co_text deleted, h2co_nopictures added in 937fb9c), 12 cases:
0 value difference, 0 file difference, report.tex identical in all 12 (no case is text; the deleted
branches were only taken by text; the data_enrichment branch skipped the optimized EDD for text only).

## Commit 2 [presentation] the six si filters removed (written 10/12/2026, before the run)
Against the snapshots of a570f1b, 12 cases:
- the 10 full cases: 0 value, 0 file, report.tex identical.
- values.json identical in all 12 (no computation changes; the pictures of MEP and Fukui were already
  drawn in si, only not shown) and PNG identical (no picture added or removed).
- h2co_si (si, ALL_SECTIONS): report.tex gains monoisotopic mass, InChI, SMILES rows; the MEP figure and
  its extrema table; the population analysis; the CDFT global indices table; the Fukui pictures (f+, f-,
  dual descriptor). No Jablonski (no spin-orbit coupling in H2CO). files.json: only the .tex hash
  (and the results JSON if its content depended on the verbosity: it does not, so unchanged).
- h2co_nopictures (si, picture options off): report.tex gains mass/InChI/SMILES, the population
  analysis and the CDFT global indices table; no MEP and no Fukui pictures (options off).

## Commit 2b [presentation] grid pictures follow their include option (written 10/12/2026, before coding)
Against the snapshots of a570f1b + the h2co_si/h2co_nopictures report.tex changes of commit 2 (the check
of 2b runs against the regenerated snapshots of commit 2, or lists the commit-2 differences as well):
flags per case (computed from snapshot.case_config): only h2co_nopictures has transitions true with
electron_density_difference false (vertical and optimized). So:
- h2co_nopictures: files.json loses the 21 grid PNG (EDD S1-S4, TDEN S1-S4 + S2_cam2, TDIP S1-S4 +
  S2_cam2, EDD T1-T3, emi EDD/TDEN/TDIP S1, emi EDD T1); values.json loses edd_isovalue and
  transition_density_isovalue of those states (present -> absent / None); Lambda, d_CT, q_CT and every
  other value unchanged; report.tex unchanged (the pictures were not shown).
- the 11 other cases: 0 difference.

## Commit 3 [presentation] output.layout full | minimal (written 10/12/2026, before the run)
Against the snapshots regenerated after 2b (or the a570f1b ones plus the 2/2b differences above):
- values.json: no difference from commit 3 (the configuration is not stored in the snapshots).
- the 10 full cases: 0 difference (the report keeps its name <name>_full_report).
- h2co_si and h2co_nopictures (minimal): files.json, the report files renamed <name>_si_report.{pdf,tex}
  -> <name>_minimal_report.{pdf,tex} (and so their hashes listed under the new names); report.tex
  identical to the si one (the minimal branches are the former si ones).
