# Options removed because never read (06/12/2026)

Step 12 of the review of 28/11/2026, Thomas Cauchy's decision. `scan_unknown_keys.py` scanned the 410 user YAML
files of that day: all had `method_consistency`, `format`, `console`, `memory`, `mayavi_headless` and
`molecule_identification`, options that were validated but never read. They were removed from the configuration
and are accepted as legacy keys (`config/yaml_loader.LEGACY_KEYS`), so that no existing file stops.
