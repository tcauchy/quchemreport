"""F4/F6/A4/D3 (up to 3ae3147): every difference with the snapshots of 143b8eb (see expected_snapshot_diffs.md).

usage (from the frozen worktree): python check_snapshots.py CASE RUN_DIR
Prints the value differences split into amplitude_print_cutoff (expected) and others (must be none),
the file differences (must be none) and the unified diff of report.tex.
"""
import difflib
import sys
from tests import snapshot

name, run_dir = sys.argv[1], sys.argv[2]
status, output = snapshot.run_case(name, run_dir)
print(f"== {name}: exit status {status}")
if status:
    print(output[-3000:]); sys.exit(1)
print("warnings:", [l[:160] for l in output.splitlines() if "arning" in l] or "none")
ref_env, ref_values, ref_tex, ref_files = snapshot.load_reference(name)
env, values, tex, files = snapshot.collect(name, run_dir)
print("environment differences:", snapshot.environment_differences(ref_env, env) or "none")
vdiff = snapshot.differences(ref_values, values, limit=10**6)
print(f"value differences: {len(vdiff)}")
for d in vdiff:
    print("   ", d)
fdiff = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
print("file differences:", fdiff or "NONE")
print("report.tex diff:")
for line in difflib.unified_diff((ref_tex or "").splitlines(), (tex or "").splitlines(), lineterm="", n=0):
    print("   ", line)
