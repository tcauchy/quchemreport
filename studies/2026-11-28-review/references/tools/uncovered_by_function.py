"""Lines never executed, grouped by function: usage uncovered_by_function.py COVERAGE.json OUT.md
(COVERAGE.json from `coverage json`). A function entirely missed is listed as such."""
import ast, json, sys, collections
cov = json.load(open(sys.argv[1]))
out = open(sys.argv[2], "w")
root = "/home/mcadmin/quchemreport_qmckl_20261119/"
for path, data in sorted(cov["files"].items()):
    missing = set(data["missing_lines"])
    if not missing:
        continue
    tree = ast.parse(open(path).read())
    funcs = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            body = node.body[1:] if (len(node.body) > 1 and isinstance(node.body[0], ast.Expr) and isinstance(getattr(node.body[0], 'value', None), ast.Constant)) else node.body
            funcs.append((node.lineno, node.end_lineno, node.name, body[0].lineno))
    def owner(line):
        best = None
        for a, b, n, s0 in funcs:
            if a <= line <= b and (best is None or a > best[0]):
                best = (a, b, n, s0)
        return best
    groups = collections.defaultdict(list)
    for line in sorted(missing):
        groups[owner(line)].append(line)
    out.write(f"\n## {path.replace(root, '')} ({len(missing)} lines)\n\n")
    executed = set(data["executed_lines"])
    for key, lines in sorted(groups.items(), key=lambda kv: kv[1][0]):
        if key is None:
            out.write(f"- module level: lines {lines}\n"); continue
        a, b, n, s0 = key
        whole = not any(l in executed for l in range(s0, b + 1))
        out.write(f"- `{n}` (l. {a}-{b}){' **never called**' if whole else ''}: {len(lines)} lines, "
                  f"{', '.join(map(str, lines[:25]))}{' ...' if len(lines) > 25 else ''}\n")
