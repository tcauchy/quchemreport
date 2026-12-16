# A3 commit [science] (geometric chirality): snapshot differences expected BEFORE the check (06/12/2026)
1. Every case: values gain derived.excited_states.mirror_distance and .chiroptical (one entry per log).
2. Chiral cases (hcfclbr_g09, hcfclbr_orca): nothing else (mirror distance 1.23 A, chiroptical True).
3. Achiral logs whose max |R| is above 1e-3 (acetone_orca: TD 0.40, OPT_ES1 4.19; possibly o2_orca or others with
   ORCA noise): the CD / CPL pictures and text files are no longer written (files.json), report.tex gets the
   "superimposable on its mirror image ... numerical noise" sentence instead of the figure, and the magnetic
   dipoles / dissymmetry factors leave their transition_dipoles (values) and the dipole pictures lose the magnetic
   arrow (files).
4. Achiral logs whose every |R| is below 1e-3 (h2co, o2_g09, hcn_ts if CD asked for): only the text of the sentence
   replacing the CD changes in report.tex ("every rotatory strength ... below" -> "superimposable ...").
Nothing else: no energy, spectrum of absorption/emission, grid or other picture may change.
