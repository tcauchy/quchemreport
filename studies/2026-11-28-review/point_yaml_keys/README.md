# Unknown keys of the YAML files (04/12/2026)

Point of the review of 28/11/2026 (finding 1.6), approved by Thomas Cauchy on 04/12/2026; commit 49c89b7
(`config/yaml_loader.py`: a warning with the closest known key; the legacy keys `output.include.NMR` and
`camera_view` only as a debug note).

## Methods
`unknown_keys.py` (read only) lists the keys that the configuration does not know in every QuChemReport YAML file
of the laboratory (example.yaml, the models of the M2 course, the files of the users): 404 files.
`warnings_new_code.py` runs the new loader on the same files.

## Results
Only two unknown keys, in every file or nearly: `output.include.NMR` (404, a field commented out in the
configuration) and `camera_view` (360); no typo (`unknown_keys_summary.txt`). The new loader gives 0 warnings on
the 404 files. The listings themselves (one path per file, with the initials of the students) are not published.
