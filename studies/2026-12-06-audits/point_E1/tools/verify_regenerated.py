"""Compare the snapshots regenerated in a frozen checkout with the independent check runs of the same
commit (check_e1.py, runs_<TAG>): they must match exactly (0 difference, files and report.tex too).

usage (from the worktree, after regeneration): python verify_regenerated.py RUNS_DIR
"""
import sys
from pathlib import Path

from tests import snapshot

base = Path(sys.argv[1])
bad = 0
for case in sorted(snapshot.CASES):
    run = base / case
    if not run.exists():
        print(case, "checked run missing")
        bad += 1
        continue
    environment, differences = snapshot.compare(case, str(run))
    if environment or differences:
        print(case, "environment differences:", environment, "result differences:", differences[:10])
        bad += 1
    else:
        print(case, "matches the checked run")
sys.exit(1 if bad else 0)
