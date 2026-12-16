"""Dump the LogData of every step of every log of tests/data (sorted JSON), with the code of
the repository given as argv[1]; output: argv[2] (jsonl)."""
import sys, os, json, glob, contextlib, io, tempfile, gzip, shutil
repo, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, repo)
from quchemreport.parser_engine.scanlog import logfile_to_obj, split_logfile
DATA = "/home/mcadmin/quchemreport_qmckl_20261119/tests/data"
files = sorted(f for f in glob.glob(DATA + "/**/*", recursive=True)
               if os.path.isfile(f) and (".log" in f or ".out" in f))
with open(out, "w") as fo:
    for f in files:
        solver = "orca" if "/orca" in f else "gaussian"
        with tempfile.TemporaryDirectory() as tmp:
            src = f
            if f.endswith(".gz"):
                src = os.path.join(tmp, os.path.basename(f)[:-3])
                with gzip.open(f, "rb") as a, open(src, "wb") as b:
                    shutil.copyfileobj(a, b)
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    os.makedirs(tmp + "/steps"); steps = [logfile_to_obj(s) for s in split_logfile(src, solver, tmp + "/steps")]
                for k, m in enumerate(steps):
                    d = json.loads(m.model_dump_json()) if hasattr(m, "model_dump_json") else m.dict()
                    fo.write(json.dumps({"file": f[len(DATA)+1:], "step": k, "model": d}, sort_keys=True, default=str) + "\n")
            except Exception as e:
                fo.write(json.dumps({"file": f[len(DATA)+1:], "error": type(e).__name__ + ": " + str(e)[:200]}) + "\n")
print("done", len(files))
