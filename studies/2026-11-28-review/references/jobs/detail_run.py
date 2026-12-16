"""Step 3b audit, detail: run some snapshot cases with the code of the checkout (cwd) into OUT/<case>.
usage (from a checkout): python detail_run.py OUT case1 case2 ...
"""
import sys
sys.path.insert(0, ".")
from tests import snapshot  # noqa: E402
out = sys.argv[1]
for name in sys.argv[2:]:
    status, output = snapshot.run_case(name, f"{out}/{name}")
    print(name, "exit", status, output[-500:] if status else "")
