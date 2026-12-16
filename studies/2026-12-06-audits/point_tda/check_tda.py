"""TDA/ORCA commit check (from point_completeness/commit2/check_c2.py): run one snapshot case with a frozen
checkout and compare it with the snapshots of that checkout (regenerated after 79e51fa), against
point_tda/expected_snapshot_diffs.md.

usage (from the worktree): python check_tda.py CASE RUN_DIR
A value difference counts as expected when its path contains full_tddft (removed), printing_limits or
section_status; any other is printed as OTHER. The stored printing_limits and section_status of the run
are printed, and the report.tex diff.
"""
import difflib
import sys

from tests import snapshot

EXPECTED = ("full_tddft", "printing_limits", "section_status")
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
head = lambda d: d.split(": ", 1)[0]          # noqa: E731
expected = [d for d in diff if any(k in head(d) for k in EXPECTED)]
other = [d for d in diff if d not in expected]
print(f"value differences: {len(diff)}, of which {len(expected)} expected paths, {len(other)} OTHER")
for d in expected[:60]:
    print("   EXP", d[:300])
for d in other[:50]:
    print("   OTHER", d[:300])
es = values["computed_data"]["comp_details"]["excited_states"]
print("printing_limits:", es.get("printing_limits"))
print("full_tddft still stored:", "full_tddft" in es)
changed = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
print("file differences:", changed or "NONE")
print("report.tex identical:", ref_tex == (tex or ""))
if tex is not None and ref_tex != tex:
    for line in list(difflib.unified_diff((ref_tex or "").splitlines(), tex.splitlines(), lineterm="", n=0))[:120]:
        print("   TEX", line[:500])
