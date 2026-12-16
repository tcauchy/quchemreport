# Broad exceptions (06/12/2026)

Step 11.2 of the review of 28/11/2026, approved by Thomas Cauchy on 06/12/2026 (four groups). Group 1, the 9 bare
`except:` of `parser_engine/scanlog.py` named [refactor]: `dump_models.py` dumps the LogData of every log of
`tests/data` (116 logs, 115 steps) with the old (89c5910) and the new code; the dumps are byte-identical. The first
try found 15 logs where pydantic refused `SCF_values = None` (a ValidationError, which is a ValueError): ValueError
was added to the exceptions of those assignments. Test: `tests/test_broad_excepts.py`.
