"""Compare the pictures of the runs k = 1, 2, 3 of one case (grid-reduction study) and draw the
boards.

usage: python compare.py CASE        (runs/<CASE>_k1, _k2, _k3 -> results/<CASE>.jsonl, boards/<CASE>_*.png)

For every PNG present in the three runs: fraction of the drawn pixels (non-white in one of the two
pictures) that differ from k = 1 by more than 16/255 on a channel (smaller differences are the
anti-aliasing of the same edge), and the iso-value and share of each k (isovalues.json). Boards: one
per kind of picture, a row per picture: the three pictures (scaled), then a crop at full resolution
(400 x 400 px of the 1200 px picture) where k = 1 and k = 3 differ most, for the three k.
"""
import glob
import json
import os
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont

S = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
case = sys.argv[1]
KS = (1, 2, 3)
runs = {k: os.path.join(S, "runs", f"{case}_k{k}") for k in KS}
folders = {k: glob.glob(os.path.join(runs[k], "output", "*"))[0] for k in KS}
isos = {k: json.load(open(os.path.join(runs[k], "isovalues.json"))) for k in KS}
names = sorted(set.intersection(*(set(n for n in os.listdir(folders[k]) if n.endswith(".png")) for k in KS)))
os.makedirs(os.path.join(S, "results"), exist_ok=True)
os.makedirs(os.path.join(S, "boards"), exist_ok=True)
FONT = ImageFont.truetype("/applis/conda_envs/quchemreport/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf", 15)
THRESHOLD = 16


def load(k, name):
    return np.asarray(Image.open(os.path.join(folders[k], name)).convert("RGB")).astype(int)


def kind(name):
    base = name.replace("_cam2", "")
    for key, label in (("-NTO-", "NTO"), ("-TDEN-", "transition_density"), ("transition", "transition_density"),
                       ("-EDD-", "EDD"), ("fukui", "fukui"), ("dual", "fukui"), ("MEP", "MEP"), ("-MO-", "MO")):
        if key in base:
            return label
    return "other"


rows = []
for name in names:
    pics = {k: load(k, name) for k in KS}
    if any(p.shape != pics[1].shape for p in pics.values()):
        continue
    white = {k: (pics[k] > 250).all(axis=2) for k in KS}
    entry = {"picture": name, "kind": kind(name)}
    for k in (2, 3):
        drawn = ~(white[1] & white[k])
        differ = (np.abs(pics[k] - pics[1]).max(axis=2) > THRESHOLD) & drawn
        entry[f"differ_k{k}"] = float(differ.sum() / max(drawn.sum(), 1))
    for k in KS:
        iso = isos[k].get("isovalues", {}).get(name.replace("_cam2", ""))
        entry[f"iso_k{k}"] = iso
    rows.append(entry)
with open(os.path.join(S, "results", f"{case}.jsonl"), "w") as fd:
    for r in rows:
        fd.write(json.dumps(r) + "\n")
with open(os.path.join(S, "results", f"{case}_times.json"), "w") as fd:
    json.dump({k: isos[k]["time_s"] for k in KS}, fd, indent=1)


def label_of(r, k):
    iso = r[f"iso_k{k}"]
    text = f"k = {k}"
    if k > 1:
        text += f"  {100 * r[f'differ_k{k}']:.1f} % px"
    if iso and iso["value"] is not None:
        text += f"\n+/-{iso['value']:.4g} ({iso['mode']}), {100 * iso['share']:.1f} %"
    return text


CELL, CROP = 360, 400
for kd in sorted({r["kind"] for r in rows} - {"other"}):
    chosen = [r for r in rows if r["kind"] == kd and "_cam2" not in r["picture"]]
    chosen = sorted(chosen, key=lambda r: -r["differ_k3"])[:6]   # the most changed first
    if not chosen:
        continue
    board = Image.new("RGB", (6 * CELL, len(chosen) * (CELL + 60) + 30), "white")
    draw = ImageDraw.Draw(board)
    draw.text((5, 5), f"{case}, {kd}: k = 1, 2, 3 (whole picture), then crop at full resolution", fill="black", font=FONT)
    for i, r in enumerate(chosen):
        y = 30 + i * (CELL + 60)
        pics = {k: load(k, r["picture"]) for k in KS}
        diff = np.abs(pics[3] - pics[1]).max(axis=2)
        h, w = diff.shape
        ys, xs = np.nonzero(diff > THRESHOLD)
        cy, cx = (int(np.median(ys)), int(np.median(xs))) if ys.size else (h // 2, w // 2)
        top, left = min(max(cy - CROP // 2, 0), h - CROP), min(max(cx - CROP // 2, 0), w - CROP)
        for j, k in enumerate(KS):
            im = Image.fromarray(pics[k].astype(np.uint8))
            board.paste(im.resize((CELL, CELL)), (j * CELL, y))
            board.paste(im.crop((left, top, left + CROP, top + CROP)).resize((CELL, CELL)), ((3 + j) * CELL, y))
            draw.text((j * CELL + 5, y + CELL + 2), label_of(r, k), fill="black", font=FONT)
        draw.text((3 * CELL + 5, y + CELL + 2), r["picture"], fill="black", font=FONT)
    board.save(os.path.join(S, "boards", f"{case}_{kd}.png"))
print(case, len(rows), "pictures compared; boards:", sorted(os.path.basename(p) for p in glob.glob(os.path.join(S, "boards", f"{case}_*.png"))))
