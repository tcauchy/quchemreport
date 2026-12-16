"""TDIP check (10/12/2026): run one snapshot case with a frozen checkout and compare it with the
snapshots of that checkout: every value difference, the differing files, the diff of report.tex.
Against tdip/expected_snapshot_diffs.md.

usage (from the worktree): python check_tdip.py CASE RUN_DIR
"""
import difflib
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
for d in diff[:60]:
    print("   ", d)
changed = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
print("file differences:", changed or "NONE")
print("report.tex identical:", ref_tex == (tex or ""))
if ref_tex != (tex or ""):
    for line in difflib.unified_diff((ref_tex or "").splitlines(), (tex or "").splitlines(), "ref", "run", n=0, lineterm=""):
        print("   TEX", line[:400])
