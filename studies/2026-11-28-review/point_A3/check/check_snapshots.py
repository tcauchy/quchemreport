"""A3 [science] (geometric chirality): every snapshot difference, listed in full, to compare with
point_A3/expected_snapshot_diffs.md (written before). Copy of point_cclib_pfd/check_snapshots.py listing all.
usage (from the frozen worktree): python check_snapshots.py CASE RUN_DIR"""
import difflib, sys
from tests import snapshot

name, run_dir = sys.argv[1], sys.argv[2]
status, output = snapshot.run_case(name, run_dir)
print(f"== {name}: exit status {status}")
if status:
    print(output[-3000:]); sys.exit(1)
ref_env, ref_values, ref_tex, ref_files = snapshot.load_reference(name)
env, values, tex, files = snapshot.collect(name, run_dir)
print("environment differences:", snapshot.environment_differences(ref_env, env) or "none")
diffs = snapshot.differences(ref_values, values, limit=10**6)
print(f"value differences ({len(diffs)}):")
for d in diffs:
    print("   ", d)
fdiff = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
print("file differences:", fdiff or "NONE")
print("report.tex identical:", ref_tex == (tex or ""))
if ref_tex != (tex or ""):
    for line in difflib.unified_diff((ref_tex or "").splitlines(), (tex or "").splitlines(), lineterm="", n=0):
        print("   tex", line[:300])
