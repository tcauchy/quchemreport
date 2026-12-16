"""Which case executes which function: usage coverage_matrix.py CTX_DIR OUT.json
CTX_DIR/<case>/cov.* are coverage data files (one folder per case). For the slow tests, the
report runs are subprocesses: their files are given the names of the tests in pid order
(pytest runs them in the collected order; the pytest process itself is the one with the
smallest pid). Output: {function: [cases]} for every function of the package, with its
executed / total body lines per case."""
import ast, glob, json, os, re, sys
from coverage import CoverageData
ctx, out = sys.argv[1], sys.argv[2]
PKG = "/home/mcadmin/quchemreport_qmckl_20261119/quchemreport"
SLOW = ["h2co_g09", "h2co_orca", "td_without_amplitudes", "td_without_rotatory_strengths",
        "orca_nto_from_td_orbitals", "orca_singlet_triplet_edd_names", "triplet_nto_names",
        "mixed_basis", "ecp_ch3i_g09", "ecp_ch3i_orca"]
labels = {}
for case in sorted(os.listdir(ctx)):
    files = sorted(glob.glob(os.path.join(ctx, case, "cov.*")),
                   key=lambda f: int(re.search(r"pid(\d+)", f).group(1)))
    if case == "slow":
        labels["slow:pytest"] = [files[0]]
        assert len(files) == 11, files
        for name, f in zip(SLOW, files[1:]):
            labels["slow:" + name] = [f]
    elif case == "snap":
        labels["snap:pytest"] = [files[0]]
        for name, f in zip(sorted(["h2co_pov", "h2co_si", "h2co_text", "hcfclbr_g09", "hcfclbr_orca", "hcn_ts", "o2_g09", "o2_orca"]), files[1:]):
            labels["snap:" + name] = [f]
    else:
        labels[case] = files
executed = {}
for lab, files in labels.items():
    lines = {}
    for f in files:
        d = CoverageData(f); d.read()
        for src in d.measured_files():
            lines.setdefault(src, set()).update(d.lines(src) or [])
    executed[lab] = lines
funcs = {}
for src in sorted(glob.glob(PKG + "/**/*.py", recursive=True)):
    tree = ast.parse(open(src).read())
    rel = os.path.relpath(src, os.path.dirname(PKG))
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            body = node.body
            if len(body) > 1 and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant):
                body = body[1:]
            span = set(range(body[0].lineno, node.end_lineno + 1))
            row = {}
            for lab, lines in executed.items():
                hit = span & lines.get(src, set())
                if hit:
                    row[lab] = len(hit)
            funcs[f"{rel}:{node.name}:{node.lineno}"] = row
json.dump({"labels": list(labels), "functions": funcs}, open(out, "w"), indent=0)
print(len(funcs), "functions;", sum(1 for r in funcs.values() if not r), "never executed")
