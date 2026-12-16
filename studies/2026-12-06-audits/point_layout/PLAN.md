# Plan: output.verbosity -> output.layout (full | minimal); content by output.include only; text removed

Direction approved by Thomas Cauchy on 10/12/2026 (three times "yes"). This plan details it; nothing coded yet.
Code at a610f79.

## 1. Finding

output.verbosity (full | si | text) mixes two things:
- the form: full = title page, headers (fancyhdr), full hashes in the provenance; si = plain title, "more
  suitable to conversion to Word for supp info" (layout.py:356);
- hidden content filters that duplicate output.include:
  - si (and text) drop: MEP map and extrema table (wavefunction.py:351), population analysis (:485), CDFT
    global indices (reactivity.py:29), Fukui pictures (reactivity.py:206), Jablonski diagram
    (excited_states.py:875), monoisotopic mass and InChI (molecule.py:142);
  - text also drops: MO pictures (wavefunction.py:249), EDD/TDEN pictures (excited_states.py:476, :751),
    optimized-state pictures (optimized_excited_states.py:228), the columns Lambda, d_CT, q_CT
    (excited_states.py:208), the state selection (every state, :375), the NTO pictures
    (isovalues.nto_pictures_drawn), and in data_enrichment the optimized-state EDD
    (optimized_excited_states.py:175).
  The flags of the computations ignore the verbosity: text computes every grid and draws 28 pictures for
  2 shown (h2co_text); si computes the MEP grids and does not show them.
Users: the ~420 production YAML files updated by the maj_yaml scripts (lumomat and users), example.yaml and
the tutorials all say "verbosity: full"; text is used only by the snapshot case h2co_text, si by h2co_si.
No script in /applis depends on the PDF name (<name>_<verbosity>_report.pdf); the lumomat web side not
checked (not on this machine).

## 2. Commits (one kind each, regeneration commits apart)

1. [presentation] text removed. `verbosity: text` stops with a message ("text was removed on <date>: use
   layout full or minimal, and output.include to leave pictures out"). The 10 text branches deleted. Case
   h2co_text converted into h2co_minimal_nopictures (si/minimal + every picture option off: a report
   without grids, the coverage text gave) or deleted (question 2). full and si reports unchanged.
2. [presentation] content decided by output.include only: the 6 si filters deleted. Expected: h2co_si
   gains what its include asks (list written before the run from its YAML); full reports unchanged.
3. [presentation] key renamed: output.layout: full | minimal (default full). The old key read:
   verbosity: full -> layout full (Note in debug, as RENAMED_KEYS); verbosity: si -> layout minimal with
   one warning ("the content now follows output.include", since commit 2); both keys -> error. PDF name
   (question 1). Code: report_type -> layout everywhere (about 100 lines, mostly parameters).
4. [refactor] docs: configuration.md, report.md, running.md, architecture.md, example.yaml, an example
   YAML for supporting information (layout minimal + include as the former si); tutorials (untracked)
   at their review.
Each: expected differences written first, 12-case check, regeneration commit, fast + slow tests.
Then a maj_yaml_layout script for the production YAML files (simulation, then applied by Thomas):
verbosity: full -> layout: full and its comment line. Not urgent: the old key keeps working.

## 3. Questions

1. PDF name: keep <name>_<layout>_report.pdf (full reports keep their name; minimal gives
   _minimal_report) - recommended, nothing changes for the ~420 files - or <name>_report.pdf.
2. h2co_text: converted to a minimal report without pictures (recommended: keeps a case without grids)
   or deleted.
3. The old key verbosity read indefinitely (recommended, ~420 files) or for a limited time.

## 4. Risks, rollback

Commit 2 shows more in si reports (intended, visible to users). The old key keeps every known YAML file
working. Each commit reverts on its own; nothing pushed or installed without approval.
