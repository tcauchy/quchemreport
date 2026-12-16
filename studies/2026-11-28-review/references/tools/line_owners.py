"""Which cases execute the lines matching a regex: line_owners.py CTX_DIR REGEX [FILE_SUBSTR]"""
import glob, os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from coverage import CoverageData
ctx, rx = sys.argv[1], re.compile(sys.argv[2]); sub = sys.argv[3] if len(sys.argv) > 3 else ""
SNAP = ["h2co_pov", "h2co_si", "h2co_text", "hcfclbr_g09", "hcfclbr_orca", "hcn_ts", "o2_g09", "o2_orca"]
SLOW = ["h2co_g09", "h2co_orca", "td_no_amp", "td_no_rot", "orca_nto", "orca_st_edd", "triplet_nto", "mixed", "ecp_g09", "ecp_orca"]
labels = {}
for case in sorted(os.listdir(ctx)):
    files = sorted(glob.glob(os.path.join(ctx, case, "cov.*")), key=lambda f: int(re.search(r"pid(\d+)", f).group(1)))
    if case == "slow":
        labels["pytest"] = [files[0]]; labels.update({"slow:" + n: [f] for n, f in zip(SLOW, files[1:])})
    elif case == "snap":
        labels["snap:pytest"] = [files[0]]; labels.update({"snap:" + n: [f] for n, f in zip(SNAP, files[1:])})
    else:
        labels[case] = files
data = {}
for lab, fs in labels.items():
    for f in fs:
        d = CoverageData(f); d.read()
        for src in d.measured_files():
            data.setdefault(lab, {}).setdefault(src, set()).update(d.lines(src) or [])
def owners(src_suffix, a, b):
    src = [s for s in glob.glob('/home/mcadmin/quchemreport_qmckl_20261119/quchemreport/**/*.py', recursive=True) if s.endswith(src_suffix)][0]
    return [l for l in labels if any(i in data.get(l, {}).get(src, set()) for i in range(a, b + 1))]


if __name__ != 'loader':
  for src in sorted(glob.glob("/home/mcadmin/quchemreport_qmckl_20261119/quchemreport/**/*.py", recursive=True)):
      if sub not in src: continue
      for i, line in enumerate(open(src), 1):
          if rx.search(line):
              who = [l for l in labels if i in data.get(l, {}).get(src, set())]
              print(f"{os.path.basename(src)}:{i}: {line.strip()[:90]}\n      -> {', '.join(who) if who else 'NOTHING'}")
