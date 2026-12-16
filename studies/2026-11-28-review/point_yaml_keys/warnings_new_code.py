"""Point "unknown YAML keys": warnings the new YAML_loader.report_unknown_keys prints on the YAML files
(read only, nothing validated or written). usage: python warnings_new_code.py FILE_OR_DIR..."""
import contextlib, io, re, sys
import yaml
sys.path.insert(0, sys.path[0])
from unknown_keys import files
from quchemreport.config.YAML_loader import report_unknown_keys
n, warn, notes = 0, 0, 0
for path in sorted(files(sys.argv[1:])):
    try:
        text = open(path, encoding="utf-8").read()
        if not (re.search(r"^common_solver\s*:", text, re.M) and re.search(r"^logfiles\s*:", text, re.M)):
            continue
        data = yaml.safe_load(text)
    except (OSError, UnicodeDecodeError, yaml.YAMLError):
        continue
    n += 1
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        report_unknown_keys(data, path)
    for line in out.getvalue().splitlines():
        if line.startswith("Warning"):
            warn += 1; print(line)
        elif line.startswith("Note"):
            notes += 1
print(f"{n} files, {warn} warnings, {notes} notes (debug files only)")
