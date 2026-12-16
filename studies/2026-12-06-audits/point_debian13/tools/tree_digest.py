import hashlib, os, sys
root = os.path.abspath(sys.argv[1])
SKIP_DIRS = {".git", "__pycache__", ".pytest_cache", "build", "dist"}
lines = []
for d, dirs, files in os.walk(root):
    dirs[:] = sorted(x for x in dirs if x not in SKIP_DIRS and not x.endswith(".egg-info"))
    for f in files:
        if f.endswith((".pyc", ".pyo")) or f == ".git":
            continue
        p = os.path.join(d, f)
        with open(p, "rb") as fd:
            lines.append(f"{hashlib.sha256(fd.read()).hexdigest()}  {os.path.relpath(p, root)}\n")
lines.sort(key=lambda s: s.split("  ", 1)[1])
if len(sys.argv) > 2:
    open(sys.argv[2], "w").writelines(lines)
print(len(lines), "files; tree digest", hashlib.sha256("".join(lines).encode()).hexdigest())
