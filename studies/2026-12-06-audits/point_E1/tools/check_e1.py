"""E1 check: run one snapshot case with a frozen checkout and compare it with the snapshots of that
checkout, against point_E1/expected_snapshot_diffs.md.

usage (from the worktree): python check_e1.py CASE RUN_DIR NEW_FIELD [NEW_FIELD ...]
A value difference counts as expected when the last key of its path is one of the NEW_FIELD names
(a field added to ComputedData by the commit, "absent / present" in the snapshot); any other is
printed as OTHER.
"""
import re
import sys

from tests import snapshot

name, run_dir, new_fields = sys.argv[1], sys.argv[2], set(sys.argv[3:])
status, output = snapshot.run_case(name, run_dir)
print(f"== {name}: exit status {status}")
if status:
    print(output[-3000:])
    sys.exit(1)
ref_env, ref_values, ref_tex, ref_files = snapshot.load_reference(name)
env, values, tex, files = snapshot.collect(name, run_dir)
print("environment differences:", snapshot.environment_differences(ref_env, env) or "none")
diff = snapshot.differences(ref_values, values, limit=10**6)
key = re.compile(r"\.([A-Za-z_]+): ")
expected = [d for d in diff if (m := key.search(d)) and m.group(1) in new_fields and "absent / present" in d]
other = [d for d in diff if d not in expected]
print(f"value differences: {len(diff)}, of which {len(expected)} new fields, {len(other)} OTHER")
for d in other[:50]:
    print("   OTHER", d)


def stored(obj, path=""):
    """(path, value) of every new field in the run's values, to read what was stored."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in new_fields:
                yield f"{path}.{k}", v
            else:
                yield from stored(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from stored(v, f"{path}[{i}]")


filled = [(p, v) for p, v in stored(values["computed_data"]) if v is not None]
print(f"new fields filled: {len(filled)}")
for p, v in filled[:40]:
    print("   ", p, str(v)[:160])
changed = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
print("file differences:", changed or "NONE")
print("report.tex identical:", ref_tex == (tex or ""))
