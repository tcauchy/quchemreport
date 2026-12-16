"""Portable-mode rules of tests/snapshot.py applied to two run folders of the same commit (cluster
and another machine): values.json.gz with the scales of the current reference snapshots, and every
PNG that differs, by pixel share. usage: python validate_portable.py RUN_A RUN_B (from the checkout)."""
import gzip, json, os, sys, hashlib
sys.path.insert(0, os.getcwd())
from tests import snapshot

a_dir, b_dir = sys.argv[1:3]
load = lambda d: snapshot.drop_provenance(json.load(gzip.open(os.path.join(d, "values.json.gz"), "rt")))
found = snapshot.differences(load(a_dir), load(b_dir), limit=1000, scales=snapshot.reference_scales())
print(f"values: {len(found)} beyond the portable rule")
for d in found:
    print("  ", d[:180])
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
pics = []
for root, _, names in os.walk(os.path.join(a_dir, "output")):
    for n in names:
        if n.endswith(".png"):
            pa = os.path.join(root, n); pb = os.path.join(b_dir, os.path.relpath(pa, a_dir))
            if sha(pa) != sha(pb):
                pics.append((snapshot.pixel_share(pa, pb), n))
print(f"pictures: {len(pics)} differ in bytes, {sum(s > snapshot.PIXEL_SHARE for s, _ in pics)} beyond {snapshot.PIXEL_SHARE:.0%}")
for s, n in sorted(pics, reverse=True):
    print(f"   {100 * s:6.2f} %  {n}{'  FAIL' if s > snapshot.PIXEL_SHARE else ''}")
