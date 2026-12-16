"""Step 12, read-only scan: unknown keys (YAML_loader.unknown_keys) of the users' YAML files listed
in /home/mcadmin/maj_yaml_quchemreport (lists of the updates approved by Thomas Cauchy; not published). Nothing is written. usage: python scan_unknown_keys.py
"""
import collections, glob, os, re, sys
sys.path.insert(0, "/applis/quchemreport")
import yaml
from quchemreport.config.YAML_loader import unknown_keys

D = "/home/mcadmin/maj_yaml_quchemreport"
paths = set()
for f in glob.glob(f"{D}/liste_*.txt") + glob.glob(f"{D}/application_*.txt"):
    for line in open(f, encoding="utf-8"):
        m = re.search(r"(/home/\S+\.ya?ml)", line)
        if m:
            paths.add(m.group(1))
keys, per_file, unreadable, missing = collections.Counter(), {}, [], []
for p in sorted(paths):
    if not os.path.isfile(p):
        missing.append(p); continue
    try:
        cfg = yaml.safe_load(open(p, encoding="utf-8"))
    except Exception as e:
        unreadable.append((p, type(e).__name__)); continue
    found = [w for w, _ in unknown_keys(cfg)]
    if found:
        per_file[p] = found
        keys.update(re.sub(r" entry \d+", " entry N", w) for w in found)
print(f"{len(paths)} files listed, {len(missing)} missing, {len(unreadable)} unreadable YAML, "
      f"{len(per_file)} with unknown keys")
for k, n in keys.most_common():
    print(f"  {n:4d}  {k}")
for p, e in unreadable:
    print("unreadable:", p, e)
