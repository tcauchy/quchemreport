"""Compare two runs of snapshot_run.py (two RUN_DIRs).

usage: python compare_runs.py RUN_A RUN_B [--rtol 0] [--json OUT.json]

- Internal values (logdata, computed_compute, computed_final): every number is compared;
  printed: how many differ, the largest relative difference |a-b|/max(|a|,|b|) and where,
  and the strings or structures that differ. With --rtol, differences up to rtol are counted
  apart (default 0: any difference is reported).
- Report files (RUN/output): PNG pixel by pixel, exact (number of pixels with any channel
  different, largest channel difference out of 255); text files (.tex, .txt, .dat, .csv,
  .xyz, .json, .md, .html) line by line; PDF files are skipped (they hold the date and time
  of the run, the .tex is compared instead); any other file by sha256.
Exit status 0 if everything is identical (or within rtol for the numbers and none for the
rest), 1 otherwise.
"""
import argparse
import gzip
import hashlib
import json
import os
import sys

import numpy as np
from PIL import Image

TEXT = (".pov", ".tex", ".txt", ".dat", ".csv", ".xyz", ".json", ".md", ".html", ".log", ".yaml")
SNAPSHOTS = ("logdata.json.gz", "computed_compute.json.gz", "computed_final.json.gz")


class Diff:
    def __init__(self):
        self.n_num = self.n_num_diff = self.n_num_over = 0
        self.max_rel, self.max_rel_path = 0.0, None
        self.other = []            # (path, a, b) for strings, types, lengths, keys

    def walk(self, a, b, path, rtol):
        if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
            if a != b:
                self.other.append((path, a, b))
            return
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            self.n_num += 1
            if a != b:
                self.n_num_diff += 1
                rel = abs(a - b) / max(abs(a), abs(b))
                if rel > self.max_rel:
                    self.max_rel, self.max_rel_path = rel, (path, a, b)
                if rel > rtol:
                    self.n_num_over += 1
            return
        if type(a) is not type(b):
            self.other.append((path, f"<{type(a).__name__}>", f"<{type(b).__name__}>"))
            return
        if isinstance(a, dict):
            for k in sorted(set(a) | set(b)):
                if k not in a or k not in b:
                    self.other.append((f"{path}.{k}", "present" if k in a else "absent",
                                       "present" if k in b else "absent"))
                else:
                    self.walk(a[k], b[k], f"{path}.{k}", rtol)
            return
        if isinstance(a, list):
            if len(a) != len(b):
                self.other.append((path, f"len {len(a)}", f"len {len(b)}"))
                return
            for i, (x, y) in enumerate(zip(a, b)):
                self.walk(x, y, f"{path}[{i}]", rtol)
            return
        if a != b:
            self.other.append((path, a, b))


def short(v, n=120):
    s = repr(v)
    return s if len(s) <= n else s[:n] + "..."


def compare_snapshots(ra, rb, rtol, out):
    ok = True
    for name in SNAPSHOTS:
        pa, pb = os.path.join(ra, name), os.path.join(rb, name)
        if not (os.path.exists(pa) and os.path.exists(pb)):
            print(f"{name}: missing in {'A' if not os.path.exists(pa) else 'B'}")
            ok = False
            continue
        with gzip.open(pa, "rt") as fa, gzip.open(pb, "rt") as fb:
            a, b = json.load(fa), json.load(fb)
        d = Diff()
        d.walk(a, b, "", rtol)
        res = {"numbers": d.n_num, "different": d.n_num_diff, "over_rtol": d.n_num_over,
               "max_rel": d.max_rel, "max_rel_at": d.max_rel_path, "other": len(d.other),
               "other_first": [(p, short(x), short(y)) for p, x, y in d.other[:20]]}
        out[name] = res
        print(f"{name}: {d.n_num} numbers, {d.n_num_diff} different ({d.n_num_over} over rtol "
              f"{rtol:g}), max relative difference {d.max_rel:.3e}"
              + (f" at {d.max_rel_path[0]} ({d.max_rel_path[1]!r} / {d.max_rel_path[2]!r})" if d.max_rel_path else "")
              + f"; {len(d.other)} other differences")
        for p, x, y in d.other[:20]:
            print(f"    {p}: {short(x)} / {short(y)}")
        ok = ok and d.n_num_over == 0 and not d.other
    return ok


def sha(path):
    with open(path, "rb") as fd:
        return hashlib.sha256(fd.read()).hexdigest()


def compare_outputs(ra, rb, out, sub="output"):
    oa, ob = os.path.join(ra, sub), os.path.join(rb, sub)
    files = lambda root: {os.path.relpath(os.path.join(d, f), root)
                          for d, _, fs in os.walk(root) for f in fs}
    fa, fb = files(oa), files(ob)
    ok = fa == fb
    for f in sorted(fa - fb):
        print(f"  only in A: {f}")
    for f in sorted(fb - fa):
        print(f"  only in B: {f}")
    png = {"n": 0, "different": 0, "max_pixels": 0, "max_pixel_share": 0.0, "max_channel": 0, "files": {}}
    text = {"n": 0, "different": []}
    other = {"n": 0, "different": [], "skipped": []}
    for f in sorted(fa & fb):
        pa, pb = os.path.join(oa, f), os.path.join(ob, f)
        ext = os.path.splitext(f)[1].lower()
        if ext == ".png":
            png["n"] += 1
            a = np.asarray(Image.open(pa).convert("RGBA"), dtype=np.int16)
            b = np.asarray(Image.open(pb).convert("RGBA"), dtype=np.int16)
            if a.shape != b.shape:
                png["different"] += 1
                png["files"][f] = {"shape": [list(a.shape), list(b.shape)]}
                ok = False
                continue
            diff = np.abs(a - b)
            npix = int(np.any(diff > 0, axis=-1).sum())
            if npix:
                share = npix / (a.shape[0] * a.shape[1])
                png["different"] += 1
                png["files"][f] = {"pixels": npix, "share": share, "max_channel": int(diff.max())}
                png["max_pixels"] = max(png["max_pixels"], npix)
                png["max_pixel_share"] = max(png["max_pixel_share"], share)
                png["max_channel"] = max(png["max_channel"], int(diff.max()))
                ok = False
        elif ext == ".pdf":
            other["skipped"].append(f)
        elif ext in TEXT:
            text["n"] += 1
            with open(pa, errors="replace") as x, open(pb, errors="replace") as y:
                la, lb = x.read().splitlines(), y.read().splitlines()
            if la != lb:
                nd = sum(1 for u, v in zip(la, lb) if u != v) + abs(len(la) - len(lb))
                first = next((i for i, (u, v) in enumerate(zip(la, lb)) if u != v), min(len(la), len(lb)))
                text["different"].append({"file": f, "lines": nd, "first_line": first + 1,
                                          "a": short(la[first] if first < len(la) else None),
                                          "b": short(lb[first] if first < len(lb) else None)})
                ok = False
        else:
            other["n"] += 1
            if sha(pa) != sha(pb):
                other["different"].append(f)
                ok = False
    out.update(files_only_a=sorted(fa - fb), files_only_b=sorted(fb - fa), png=png, text=text, other=other)
    print(f"PNG: {png['n']} pictures, {png['different']} different; largest: {png['max_pixels']} pixels "
          f"({100 * png['max_pixel_share']:.4f} %), largest channel difference {png['max_channel']}/255")
    for f, v in sorted(png["files"].items()):
        print(f"    {f}: {v}")
    print(f"text: {text['n']} files, {len(text['different'])} different")
    for v in text["different"]:
        print(f"    {v['file']}: {v['lines']} lines, first line {v['first_line']}: {v['a']} / {v['b']}")
    print(f"other: {other['n']} files, {len(other['different'])} different {other['different']}; "
          f"skipped (PDF): {len(other['skipped'])}")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_a")
    ap.add_argument("run_b")
    ap.add_argument("--rtol", type=float, default=0.0)
    ap.add_argument("--json")
    args = ap.parse_args()
    out = {"a": args.run_a, "b": args.run_b, "rtol": args.rtol}
    for r, k in ((args.run_a, "info_a"), (args.run_b, "info_b")):
        p = os.path.join(r, "run_info.json")
        out[k] = json.load(open(p)) if os.path.exists(p) else None
    print(f"A: {args.run_a}\nB: {args.run_b}")
    ok = compare_snapshots(args.run_a, args.run_b, args.rtol, out)
    ok = compare_outputs(args.run_a, args.run_b, out) and ok
    if os.path.isdir(os.path.join(args.run_a, "pov_scenes")) or os.path.isdir(os.path.join(args.run_b, "pov_scenes")):
        print("POV-Ray scenes (pov_scenes/):")
        scenes = {}
        ok = compare_outputs(args.run_a, args.run_b, scenes, "pov_scenes") and ok
        out["pov_scenes"] = scenes
    out["identical"] = ok
    print("IDENTICAL" if ok else "DIFFERENT")
    if args.json:
        with open(args.json, "w") as fd:
            json.dump(out, fd, indent=1, default=str)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
