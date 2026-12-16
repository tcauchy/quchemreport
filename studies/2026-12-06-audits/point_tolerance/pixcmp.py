import sys, os, glob, json
import numpy as np
from PIL import Image
def stats(a, b):
    a = np.asarray(Image.open(a).convert("RGB")).astype(int); b = np.asarray(Image.open(b).convert("RGB")).astype(int)
    if a.shape != b.shape: return None
    d = np.abs(a - b).max(axis=2)
    n = d.size
    return dict(frac=(d > 0).sum() / n, frac16=(d > 16).sum() / n, frac64=(d > 64).sum() / n, maxd=int(d.max()))
def pairs(dir_a, dir_b, label):
    out = []
    for pa in sorted(glob.glob(os.path.join(dir_a, "img-*.png"))):
        pb = os.path.join(dir_b, os.path.basename(pa))
        if os.path.exists(pb):
            s = stats(pa, pb)
            if s and s["maxd"] > 0:
                out.append((label, os.path.basename(pa), s))
    return out
rows = []
V = "validation/revue_complete_20261128"
D = "validation/audits_20261206/point_debian13"
# noise: Debian office arrays (old code) vs cluster, after TDIP fix the TDIP-T3 pair excluded
for case in ("o2_g09", "hcfclbr_g09"):
    o = f"{D}/office_9e549c1/qcr_debian13_dump/{case}_run1/output/{case}" if case == "o2_g09" else f"{D}/office_9e549c1/qcr_debian13_dump/{case}/output/{case}"
    rows += [r for r in pairs(f"{D}/cluster_9e549c1/{case}/output/{case}", o, "NOISE debian") if "TDIP-T3" not in r[1]]
# real: isovalue rule (E4 run -> isovalues run)
for case in os.listdir(f"{V}/point_isovalues/runs"):
    rows += pairs(f"validation/audits_20261206/point_E4/snapshots/runs/{case}/output/{case}", f"{V}/point_isovalues/runs/{case}/output/{case}", "REAL isovalue rule")
# real: grid reduction k1 vs k2
for mol in ("h2co", "camphor", "azulene"):
    a = glob.glob(f"studies/2026-12-09-grid-reduction/runs/{mol}_k1/**/img-*.png", recursive=True)
    if a:
        da = os.path.dirname(a[0]); db = da.replace(f"{mol}_k1", f"{mol}_k2")
        rows += pairs(da, db, "REAL grid k1->k2")
# real: TDIP-T3 centre
rows += pairs(f"{D}/cluster_9e549c1/o2_g09/output/o2_g09", f"{D}/tdip/runs_477f2c7/o2_g09/output/o2_g09", "REAL tdip centre")
json.dump([(l, n, s) for l, n, s in rows], open(sys.argv[1], "w"))
for label in sorted({r[0] for r in rows}):
    rs = [r[2] for r in rows if r[0] == label]
    fr = sorted(s["frac"] for s in rs)
    under2 = sum(1 for s in rs if s["frac"] <= 0.02)
    f16 = sorted(s["frac16"] for s in rs)
    print(f"{label:22s} pictures differing {len(rs):4d} | frac: min {fr[0]:.4f} median {fr[len(fr)//2]:.4f} max {fr[-1]:.4f} | <=2%: {under2} | frac>16/255: min {f16[0]:.5f} max {f16[-1]:.5f} | maxd min {min(s['maxd'] for s in rs)}")
