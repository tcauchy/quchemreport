"""Point "unknown YAML keys" (finding 1.6, Codex 3b), 04/12/2026: keys of quchemreport YAML files that
no field of quchemreport.config.config.Config knows (pydantic ignores them silently).
Read only. usage: python unknown_keys.py FILE_OR_DIR...   (PYTHONPATH = quchemreport checkout)
Prints each file with its unknown keys (dotted paths), then the count of every unknown key."""
import collections, os, re, sys, typing
import yaml
from pydantic import BaseModel
from quchemreport.config.config import Config

PRUNE = {"anaconda3", "miniconda3", ".conda", "conda", ".cache", "site-packages", "node_modules", ".git"}


def model_of(annotation):
    """The BaseModel class inside an annotation (Optional[X], List[X], X), or None."""
    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return annotation
    for arg in typing.get_args(annotation):
        m = model_of(arg)
        if m:
            return m
    return None


def unknown(data, model, path=""):
    out = []
    if not isinstance(data, dict):
        return out
    fields = {}
    for name, f in model.model_fields.items():
        fields[name] = f
        if f.alias:
            fields[f.alias] = f
    for key, value in data.items():
        p = f"{path}.{key}" if path else str(key)
        if key not in fields:
            if model.model_config.get("extra") != "forbid":
                out.append(p)
            continue
        sub = model_of(fields[key].annotation)
        if sub is None:
            continue
        if isinstance(value, list):
            for v in value:
                out += unknown(v, sub, p + "[]")
        else:
            out += unknown(value, sub, p)
    return out


def files(args):
    for a in args:
        if os.path.isfile(a):
            yield a
            continue
        for root, dirs, names in os.walk(a):
            dirs[:] = [d for d in dirs if d not in PRUNE and not os.path.islink(os.path.join(root, d))]
            for n in names:
                if n.endswith((".yaml", ".yml")):
                    yield os.path.join(root, n)


counts, nfiles, nwith, bad = collections.Counter(), 0, 0, 0
for path in sorted(files(sys.argv[1:])):
    try:
        text = open(path, encoding="utf-8").read()
    except (OSError, UnicodeDecodeError):
        continue
    if not (re.search(r"^common_solver\s*:", text, re.M) and re.search(r"^logfiles\s*:", text, re.M)):
        continue
    try:
        data = yaml.safe_load(text)
    except yaml.YAMLError:
        bad += 1
        continue
    nfiles += 1
    keys = unknown(data, Config)
    if keys:
        nwith += 1
        print(path, keys)
    counts.update(keys)
print(f"\n{nfiles} quchemreport YAML files read ({bad} invalid YAML skipped), {nwith} with unknown keys")
for k, n in counts.most_common():
    print(f"{n:5d}  {k}")
