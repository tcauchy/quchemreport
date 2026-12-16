"""Parse every log of tests/data (all steps) with the quchemreport of the current directory and
write one JSON line per step: path, step, model (LogData.model_dump) or the exception raised.
Used to prove that narrowing the bare excepts of scanlog (review step 11) changes no value:
run once in the frozen worktree before the change, once in the copy after, and compare.

usage: cd CHECKOUT && python dump_models.py OUTPUT.jsonl
"""
import contextlib, glob, io, json, os, re, sys
sys.path.insert(0, os.getcwd())
from tests.helpers import read_steps

out = open(sys.argv[1], "w")
data = os.path.join(os.getcwd(), "tests", "data")
paths = sorted(glob.glob(os.path.join(data, "**", "*.log.gz"), recursive=True)
               + glob.glob(os.path.join(data, "**", "*.out.gz"), recursive=True))
for path in paths:
    rel = os.path.relpath(path, data)
    solver = "orca" if rel.startswith("orca") else "gaussian"
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err):
            steps = read_steps(rel[:-3], solver)      # tests.datafiles.log uncompresses a copy
        for k, m in enumerate(steps):
            line = json.dumps({"path": rel, "step": k, "model": m.model_dump(mode="json")}, sort_keys=True, default=str)
            out.write(re.sub(r"/tmp/quchemreport_tests_[^/]+/", "<tmp>/", line) + "\n")   # copy folder of each run
    except Exception as e:
        out.write(json.dumps({"path": rel, "error": f"{type(e).__name__}: {e}"}) + "\n")
    out.write(json.dumps({"path": rel, "stderr": err.getvalue()}) + "\n")
print(len(paths), "logs")
