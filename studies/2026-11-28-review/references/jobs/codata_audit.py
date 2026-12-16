"""Audit of the [science] change of step 3b, CODATA 2022 and cclib's factors (29/11/2026).

Run from a frozen checkout of the change (cwd = checkout): every snapshot case is run, and ALL
the differences with the stored snapshots are listed, grouped by field (indices removed), with
the smallest and largest relative change (new/old - 1), to compare with the ratios written in
the commit messages of the change audited. Every differing line of report.tex is printed.
usage: python codata_audit.py   (from the checkout, under xvfb-run)
"""
import collections
import re
import sys
import tempfile

sys.path.insert(0, ".")
from tests import snapshot  # noqa: E402



def walk(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append((f"{path}.{k}", "presence", None))
            else:
                walk(a[k], b[k], f"{path}.{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, "length", None))
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]", out)
    elif a != b:
        ratio = None
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and a != 0:
            ratio = b / a
        out.append((path, "value", ratio))


for name in sorted(snapshot.CASES):
    with tempfile.TemporaryDirectory() as tmp:
        status, output = snapshot.run_case(name, tmp)
        if status != 0:
            print(f"== {name}: REPORT FAILED ({status})\n{output[-2000:]}")
            continue
        ref_env, ref_values, ref_tex, ref_files = snapshot.load_reference(name)
        env, values, tex, files = snapshot.collect(name, tmp)
        diffs = []
        walk(ref_values, values, "", diffs)
        groups = collections.defaultdict(list)
        for path, kind, ratio in diffs:
            groups[(re.sub(r"\[\d+\]", "[]", path), kind)].append(ratio)
        print(f"== {name}: env diff {snapshot.environment_differences(ref_env, env)}; "
              f"{len(diffs)} values differ")
        for (path, kind), ratios in sorted(groups.items()):
            r = [x - 1 for x in ratios if x is not None]
            print(f"   {kind:8s} {len(ratios):7d}  {path}"
                  + (f"   new/old-1 in [{min(r):+.3e}, {max(r):+.3e}]" if r else ""))
        changed = [f for f in sorted(set(ref_files) | set(files)) if ref_files.get(f) != files.get(f)]
        print(f"   files changed ({len(changed)}): {changed}")
        a, b = ref_tex.splitlines(), (tex or "").splitlines()
        tex_lines = [i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y]
        print(f"   report.tex: {len(a)} / {len(b)} lines, differing lines {tex_lines}")
        for i in tex_lines:
            print(f"      {a[i-1][:110]!r}\n   -> {b[i-1][:110]!r}")
