"""Assemble the picture boards of the iso-value study (08/12/2026): one PNG per case,
one row per picture, one column per rule (current, fixedA, A, fixedB, B; see board_run.py).

usage: python make_boards.py [CASE ...]     (default: every boards/<case>/board)
Environment: BOARD_DIR (default boards), BOARD_COLUMNS (default current,fixedA,A,fixedB,B).
Writes <BOARD_DIR>/<case>.png and <BOARD_DIR>/all_boards.pdf (one page per case).
"""
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

S = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIR = os.environ.get("BOARD_DIR", "boards")
RULES = os.environ.get("BOARD_COLUMNS", "current,fixedA,A,fixedB,B").split(",")
TITLES = {"current": "today\n(20/30 % of the sum, per sign)",
          "fixedA": "fixed A\n0.05 / 0.0025",
          "A": "rule A\nmin(fixed A, 50 %)",
          "fixedB": "fixed B\n0.03 / 0.001",
          "B": "rule B\nmin(fixed B, 70 %)",
          "T": "rule T\n0.05 in [30, 80 %] / 0.0025 in [15, 50 %]"}


def board(case):
    d = os.path.join(S, DIR, case, "board")
    recs = {}
    for line in open(os.path.join(d, "board.jsonl")):
        r = json.loads(line)
        recs[(r["picture"], r["rule"])] = r
    pictures = list(dict.fromkeys(p for p, _ in recs))
    fig, axes = plt.subplots(len(pictures), len(RULES), figsize=(2.6 * len(RULES), 2.75 * len(pictures)),
                             squeeze=False)
    for i, pic in enumerate(pictures):
        stem = pic[:-4]
        for j, rule in enumerate(RULES):
            ax = axes[i][j]
            ax.set_xticks([])
            ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            path = os.path.join(d, f"{stem}__{rule}.png")
            if os.path.isfile(path):
                ax.imshow(mpimg.imread(path))
            if i == 0:
                ax.set_title(TITLES[rule], fontsize=9)
            if j == 0:
                ax.set_ylabel(stem.replace("img-", "").replace("-MO-", " "), fontsize=8)
            r = recs.get((pic, rule))
            if r:
                iso = r["iso"]
                if isinstance(iso, list):
                    iso = "+{:.3g} / -{:.3g}".format(*[x if x is not None else float("nan") for x in iso])
                else:
                    iso = f"{iso:.3g}"
                text = f"iso {iso}   {100 * r['share']:.0f} %"
                if r["fallback"]:
                    text += f"  ({r['fallback'] if isinstance(r['fallback'], str) else '% used'})"
                ax.set_xlabel(text, fontsize=8, color="firebrick" if r["fallback"] else "black")
    fig.suptitle(f"{case}: share = part of psi^2 (orbitals) or |f| (densities) enclosed", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / fig.get_figheight()))
    return fig


if __name__ == "__main__":
    cases = sys.argv[1:] or sorted(os.path.basename(os.path.dirname(p))
                                   for p in glob.glob(os.path.join(S, DIR, "*", "board")))
    with PdfPages(os.path.join(S, DIR, "all_boards.pdf")) as pdf:
        for case in cases:
            fig = board(case)
            fig.savefig(os.path.join(S, DIR, f"{case}.png"), dpi=110)
            pdf.savefig(fig)
            plt.close(fig)
            print(case, "done")
