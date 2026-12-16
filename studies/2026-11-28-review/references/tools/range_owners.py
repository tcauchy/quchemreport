"""Which cases execute some line ranges: range_owners.py CTX_DIR FILE:START-END=label ..."""
import os, runpy, sys
args = sys.argv[2:]
sys.argv = [sys.argv[0], sys.argv[1], "^$"]
ns = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "line_owners.py"), run_name="loader")
for a in args:
    spec, label = a.split("=", 1)
    f, r = spec.split(":"); lo, hi = map(int, r.split("-"))
    who = ns["owners"](f, lo, hi)
    print(f"{label:55s} {' '.join(w.replace('snap:', 's:').replace('slow:', 'S:') for w in who) or 'NOTHING'}")
