"""E4 renames (3fa128a fields, 3877171 file names): prove that the snapshot differences are ONLY names.

usage (from the frozen worktree, environment of tests/run_tests.sh): python check_snapshots.py CASE RUN_DIR
Runs the case and prints every difference with the reference (no limit); then, once the old names of
the reference are replaced by the new ones (FIELDS in the values; FILES in the file names and in
report.tex), the differences that remain: there must be none, except the sha256 of the report .tex
(its \\includegraphics name the pictures) and of the POV-Ray scenes if they hold their file name.
"""
import re, sys
from tests import snapshot

FIELDS = {"SP_plus": "f_plus", "SP_minus": "f_minus", "dual": "dual_descriptor", "rho_voxels": "voxels",
          "TD_output": "ES_densities", "abso_spectrum": "absorption_spectrum", "emi_spectrum": "emission_spectrum",
          "fplus_lambda_hirshfeld": "condensed_fplus_hirshfeld", "fminus_lambda_hirshfeld": "condensed_fminus_hirshfeld",
          "fdual_lambda_hirshfeld": "condensed_dual_hirshfeld", "fplus_lambda_mulliken": "condensed_fplus_mulliken",
          "fminus_lambda_mulliken": "condensed_fminus_mulliken", "fdual_lambda_mulliken": "condensed_dual_mulliken",
          "Khi": "Chi", "smi": "smiles"}
# rho_voxels is renamed in FukuiData only (MEP_maps.rho_voxels keeps its name)
FILES = [("img-fukui-SP_plus", "img-fukui-f_plus"), ("img-fukui-SP_minus", "img-fukui-f_minus"),
         ("img-Fdual", "img-dual_descriptor"), ("_report.txt.", "_report.")]

def rename(v, cls=None):
    if isinstance(v, dict):
        c = v.get("__class__", cls)
        out = {}
        for k, x in v.items():
            new = k
            if k in FIELDS and not (k == "rho_voxels" and c != "FukuiData"):
                new = FIELDS[k]
            out[new] = rename(x, c)
        return out
    if isinstance(v, list):
        return [rename(x, cls) for x in v]
    return v

def new_name(s):
    for a, b in FILES:
        s = s.replace(a, b)
    return s

name, run_dir = sys.argv[1], sys.argv[2]
status, output = snapshot.run_case(name, run_dir)
print(f"== {name}: exit status {status}")
if status:
    print(output[-3000:]); sys.exit(1)
ref_env, ref_values, ref_tex, ref_files = snapshot.load_reference(name)
env, values, tex, files = snapshot.collect(name, run_dir)
print("environment differences:", snapshot.environment_differences(ref_env, env) or "none")
print("all value differences (raw):")
for d in snapshot.differences(ref_values, values, limit=10**6):
    print("   ", d)
rest = snapshot.differences(rename(ref_values), values, limit=10**6)
print("value differences once the fields are renamed:", rest or "NONE")
ref_files_new = {new_name(k): v for k, v in ref_files.items()}
print("files only in the reference (renamed):", sorted(set(ref_files_new) - set(files)) or "none")
print("files only in the new run:", sorted(set(files) - set(ref_files_new)) or "none")
fdiff = [f for f in sorted(set(ref_files_new) & set(files)) if ref_files_new[f] != files[f]]
print("same name, different content:", fdiff or "NONE")
print("report.tex identical once the file names are renamed:", new_name(ref_tex or "") == (tex or ""))
if new_name(ref_tex or "") != (tex or ""):
    import difflib
    sys.stdout.writelines(list(difflib.unified_diff(new_name(ref_tex).splitlines(True), tex.splitlines(True), "ref", "new"))[:80])
