"""E4: the regenerated snapshots (working tree) against those of git HEAD, offline: once the old names
are replaced (check_snapshots.FIELDS / FILES), values.json.gz must be equal, files.json equal except
the sha256 of the report .tex, report.tex equal. usage (repository root): python compare_regenerated.py"""
import gzip, json, os, subprocess, sys
sys.argv = ["x", "none", "none"]                       # check_snapshots reads argv at import: avoid it
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "check_snapshots.py")).read().split("name, run_dir = sys.argv")[0]
ns = {}; exec(src.replace("from tests import snapshot", ""), ns)
rename, new_name = ns["rename"], ns["new_name"]

def git(path, binary=False):
    out = subprocess.run(["git", "show", f"HEAD:{path}"], capture_output=True, check=True).stdout
    return out if binary else out.decode()

ok = True
for case in sorted(os.listdir("tests/snapshots")):
    d = f"tests/snapshots/{case}"
    old_v = json.loads(gzip.decompress(git(f"{d}/values.json.gz", True)))
    new_v = json.load(gzip.open(f"{d}/values.json.gz", "rt"))
    old_f, new_f = json.loads(git(f"{d}/files.json")), json.load(open(f"{d}/files.json"))
    old_t, new_t = git(f"{d}/report.tex"), open(f"{d}/report.tex").read()
    old_f = {new_name(k): v for k, v in old_f.items()}
    fdiff = sorted(k for k in set(old_f) | set(new_f) if old_f.get(k) != new_f.get(k))
    good = (rename(old_v) == new_v and new_name(old_t) == new_t
            and all(k.endswith("_report.tex") for k in fdiff))
    ok &= good
    print(f"{case:14s} values {'equal' if rename(old_v) == new_v else 'DIFFER'}; report.tex "
          f"{'equal' if new_name(old_t) == new_t else 'DIFFERS'}; files differing: {fdiff or 'none'}")
print("ONLY NAMES CHANGED" if ok else "OTHER DIFFERENCES: look")
