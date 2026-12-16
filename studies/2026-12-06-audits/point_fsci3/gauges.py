"""F-SCI-3 study (14/12/2026): R(length) read by cclib vs R(velocity) computed by QuChemReport
(chiroptics.rotatory_strengths_velocity) for every TD log with both, and the sign disagreements.

For each log: number of states, states with |R| >= 1 (1e-40 cgs) in either gauge whose signs differ, their
share of sum|R(length)|, and the largest |R| among them. Read-only; cclib of /applis.
usage: python gauges.py LOG...
"""
import gzip, os, shutil, sys, tempfile
import numpy as np
import cclib
from quchemreport.data_enrichment.chiroptics import rotatory_strengths_velocity

THRESHOLD = 1.0
print("log\tprogram\tstates\tdisagree(|R|>=1)\tshare_of_sum|R_len|\tlist k:Rlen/Rvel")
for path in sys.argv[1:]:
    tmp = None
    if path.endswith(".gz"):
        tmp = tempfile.NamedTemporaryFile(suffix=os.path.splitext(path[:-3])[1], delete=False)
        shutil.copyfileobj(gzip.open(path), tmp); tmp.close()
    try:
        d = cclib.io.ccread(tmp.name if tmp else path)
    except Exception as e:
        print(f"{path}\tREAD ERROR {e}"); continue
    finally:
        if tmp: os.unlink(tmp.name)
    rl = getattr(d, "etrotats", None)
    vel, mag, en = getattr(d, "etveldips", None), getattr(d, "etmagdips", None), getattr(d, "etenergies", None)
    if rl is None or vel is None or mag is None or en is None:
        continue
    rv = rotatory_strengths_velocity(en, vel, mag)
    if rv is None or len(rv) != len(rl):
        continue
    rl, rv = np.asarray(rl, float), np.asarray(rv, float)
    bad = [k for k in range(len(rl)) if max(abs(rl[k]), abs(rv[k])) >= THRESHOLD and np.sign(rl[k]) != np.sign(rv[k])]
    total = np.sum(np.abs(rl)) or 1.0
    share = np.sum(np.abs(rl[bad])) / total
    items = " ".join(f"S{k+1}:{rl[k]:+.2f}/{rv[k]:+.2f}" for k in bad)
    print(f"{path}\t{d.metadata.get('package')} {d.metadata.get('package_version','')}\t{len(rl)}\t{len(bad)}\t{share:.2f}\t{items}")
