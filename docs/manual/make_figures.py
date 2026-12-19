"""Figures of the manual (docs/manual/figures), composed from three reports (QuChemReport ebe43f6,
14/12/2026; logs of tests/data at 888d2ab: every excitation amplitude printed):

- R1_acetone_gaussian: examples/acetone/gaussian/report.yaml with the logs of tests/data/gaussian/acetone;
- R2_acetone_orca: examples/acetone/orca/report.yaml with the logs of tests/data/orca7/acetone;
- R3_camphor_gaussian: examples/camphor/gaussian/report.yaml with the logs of tests/data/gaussian/camphor;
  figures 9 and 10 remade on 15/12/2026 with QuChemReport d86a213 (CD and CPL from R(velocity) for full
  TD-DFT, audit finding F-SCI-3; job 63375).

Figures 1, 10 and 11 remade on 19/12/2026 from the three reports of QuChemReport 27ecd20 (cclib 7c6a8b28),
installed version, job 64624 (validation/manual_point4_20261218/timing, folders *_new): emission and
phosphorescence curves in stimulated-emission coefficients (F-SCI-6). The report of acetone moved by a page
from Fukui onwards, hence pages 1, 4, 6, 9 in figure 1 (pages 1, 4, 6, 8 before).

Make each report in a folder of that name (logs gunzipped beside its report.yaml), all under one
folder RUNS, then, with the python of the conda environment (Pillow; pdftoppm for figure 1):

    python -I docs/manual/make_figures.py RUNS [fig01 ...]
"""
import subprocess, sys, tempfile
from pathlib import Path
from PIL import Image, ImageDraw

RUNS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("runs")
OUT = Path(__file__).resolve().parent / "figures"
R1 = RUNS / "R1_acetone_gaussian/output/acetone"


def pages(pdf, numbers, dpi=70):
    """PIL images of the pages of a PDF (pdftoppm)."""
    with tempfile.TemporaryDirectory() as tmp:
        out = []
        for n in numbers:
            subprocess.run(["pdftoppm", "-r", str(dpi), "-png", "-f", str(n), "-l", str(n), str(pdf),
                            f"{tmp}/p{n}"], check=True)
            out.append(Image.open(next(Path(tmp).glob(f"p{n}*.png"))).convert("RGB").copy())
        return out


def row(images, gap=24, border=True):
    """Images side by side on white, each with a thin grey frame."""
    h = max(im.height for im in images)
    w = sum(im.width for im in images) + gap * (len(images) - 1)
    out = Image.new("RGB", (w, h), "white")
    x = 0
    for im in images:
        out.paste(im, (x, 0))
        if border:
            ImageDraw.Draw(out).rectangle([x, 0, x + im.width - 1, im.height - 1], outline=(160, 160, 160))
        x += im.width + gap
    return out


def save(image, name, width):
    if image.width > width:
        image = image.resize((width, round(image.height * width / image.width)), Image.LANCZOS)
    image.save(OUT / f"{name}.png", optimize=True)
    print(name, image.size, (OUT / f"{name}.png").stat().st_size // 1024, "KiB")


def fig01():
    save(row(pages(R1 / "acetone_full_report.pdf", [1, 4, 6, 9])), "fig01_overview", 1400)


R2 = RUNS / "R2_acetone_orca/output/acetone"
R3 = RUNS / "R3_camphor_gaussian/output/camphor"


def panels(name, items, ncols, width=1400, panel_in=2.6):
    """Pictures side by side with a label under each (matplotlib), saved as a figure of the manual.
    items: (path, label) pairs; label texts are copied from the captions of the reports."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    nrows = (len(items) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(panel_in * ncols, panel_in * nrows * 1.08))
    for ax in getattr(axes, "flat", [axes]):
        ax.axis("off")
    for ax, (path, label) in zip(getattr(axes, "flat", [axes]), items):
        ax.imshow(Image.open(path).convert("RGB"))
        ax.set_title(label, y=-0.1, fontsize=10)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.12 / nrows, wspace=0.03, hspace=0.18)
    fig.savefig(OUT / f"{name}.png", dpi=width / (panel_in * ncols))
    plt.close(fig)
    im = Image.open(OUT / f"{name}.png").convert("RGB")
    im.save(OUT / f"{name}.png", optimize=True)
    print(name, im.size, (OUT / f"{name}.png").stat().st_size // 1024, "KiB")


def fig02():
    panels("fig02_molecule", [(R1 / "img-log1-TOPOLOGY.png", "atom numbers"),
                              (R1 / "img-log1-GSDIP.png", "ground-state dipole, 2.86 D")], 2, 900)


def fig03():
    panels("fig03_orbitals", [(R1 / "img-log1-MO-homo-1.png", "HOMO-1 (±0.05, 81 %)"),
                              (R1 / "img-log1-MO-homo.png", "HOMO (±0.0618, 80 %)"),
                              (R1 / "img-log1-MO-lumo.png", "LUMO (±0.05, 79 %)"),
                              (R1 / "img-log1-MO-lumo+1.png", "LUMO+1 (±0.05, 44 %)")], 4)


def fig04():
    mep = Image.open(R1 / "img-log1-MEP.png").convert("RGB")
    bar = Image.open(R1 / "img-log1-MEP_colorbar.png").convert("RGB")
    bar = bar.resize((mep.width, round(bar.height * mep.width / bar.width)), Image.LANCZOS)
    out = Image.new("RGB", (mep.width, mep.height + bar.height), "white")
    out.paste(mep, (0, 0)); out.paste(bar, (0, mep.height))
    save(out, "fig04_mep", 700)


def fig05():
    panels("fig05_fukui", [(R1 / "img-fukui-f_plus.png", "f+ (±0.00464, 50 %)"),
                           (R1 / "img-fukui-f_minus.png", "f- (±0.00678, 50 %)"),
                           (R1 / "img-dual_descriptor.png", "dual descriptor (±0.0173, 50 %)")], 3, 1200)


def fig06():
    save(Image.open(R1 / "img-log3-UV-Abso-Spectrum.png").convert("RGB"), "fig06_absorption", 800)


def fig07():
    panels("fig07_states", [(R2 / "img-log2-EDD-S1.png", "S1: density difference"),
                            (R2 / "img-log2-TDEN-S1.png", "S1: transition density"),
                            (R2 / "img-log2-TDIP-S1.png", "S1: transition dipole, f = 0.000"),
                            (R2 / "img-log2-EDD-S2.png", "S2: density difference"),
                            (R2 / "img-log2-TDEN-S2.png", "S2: transition density"),
                            (R2 / "img-log2-TDIP-S2.png", "S2: transition dipole, f = 0.026")], 3, 1200)


def fig08():
    panels("fig08_nto", [(R2 / "img-log2-NTO-S1-pair1-MO-hole.png", "S1: hole"),
                         (R2 / "img-log2-NTO-S1-pair1-MO-electron.png", "S1: electron"),
                         (R2 / "img-log2-NTO-S2-pair1-MO-hole.png", "S2: hole"),
                         (R2 / "img-log2-NTO-S2-pair1-MO-electron.png", "S2: electron")], 4)


def fig09():
    panels("fig09_chirality", [(R3 / "img-log3-UV-CD-Spectrum.png", "CD spectrum, R (velocity)"),
                               (R3 / "img-log3-TDIP-S1.png", "S1: electric (blue) and magnetic (magenta) dipoles")], 2, 1200,
           panel_in=3.6)


def fig10():
    panels("fig10_emission", [(R2 / "img-log7-emi-EDD-S1.png", "acetone S1: emission density difference"),
                              (R3 / "img-log4-UV-CD-Emi-Spectrum.png", "camphor: CPL spectrum, R (velocity)")], 2, 1200, panel_in=3.6)


def fig11():
    panels("fig11_soc", [(R2 / "img-log4-Jablonski.png", "Jablonski-Perrin diagram (TD_SOC)"),
                         (R2 / "img-log9-Phospho-Spectrum.png", "phosphorescence (OPT_ET1_SOC)")], 2, 1300, panel_in=3.6)


FIGURES = [f"fig{i:02d}" for i in range(1, 12)]
for name in sys.argv[2:] or FIGURES:
    globals()[name]()
