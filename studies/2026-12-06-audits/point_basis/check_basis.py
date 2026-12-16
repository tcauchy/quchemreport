"""F-SCI-1 check (copy of manual_update_20261214/check/check_data.py): run one snapshot case with
a frozen checkout and compare it with the snapshots of that checkout, against
validation/audits_20261206/point_basis/expected_snapshot_diffs.md (no difference expected).

usage (from the worktree): python check_data.py CASE RUN_DIR
Every value difference is printed, grouped by its path with the indices removed (first 3 examples each),
with the environment, file and report.tex differences. The classification against the prediction is done
by reading this output.
"""
import collections
import difflib
import re
import sys

from tests import snapshot

name, run_dir = sys.argv[1], sys.argv[2]
status, output = snapshot.run_case(name, run_dir)
print(f"== {name}: exit status {status}")
if status:
    print(output[-3000:])
    sys.exit(1)
ref_env, ref_values, ref_tex, ref_files = snapshot.load_reference(name)
env, values, tex, files = snapshot.collect(name, run_dir)
print("environment differences:", snapshot.environment_differences(ref_env, env) or "none")
diff = snapshot.differences(ref_values, values, limit=10**6)
print(f"value differences: {len(diff)}")
groups = collections.defaultdict(list)
for d in diff:
    groups[re.sub(r"\[\d+\]", "[]", d.split(": ", 1)[0])].append(d)
for path, items in sorted(groups.items()):
    print(f"   {len(items):5d}  {path}")
    for d in items[:3]:
        print("            ", d[:260])
changed = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
print(f"file differences ({len(changed)}):", changed or "NONE")
print("report.tex identical:", ref_tex == (tex or ""))
if tex is not None and ref_tex != tex:
    for line in list(difflib.unified_diff((ref_tex or "").splitlines(), tex.splitlines(), lineterm="", n=0))[:200]:
        print("   TEX", line[:500])
