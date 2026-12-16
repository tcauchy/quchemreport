"""The condensed Fukui table fits the page: since 08/12/2026 its title held the reference, on one line, and the table was
88.5 pt wider than the text, cut at the edge of the page (seen on 16/12/2026)."""
import re
import subprocess

from pylatex import Section

from quchemreport.report_generator import layout, reactivity


def overfull(doc, tmp_path):
    """Widths (pt) beyond the text of the boxes of a document, as pdflatex gives them."""
    doc.generate_tex(str(tmp_path / "x"))
    log = subprocess.run(["pdflatex", "-draftmode", "-interaction=nonstopmode", "x.tex"], cwd=tmp_path, text=True,
                         errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
    assert "Fatal error" not in log and "\n!" not in log, log[-1500:]
    return [float(w) for w in re.findall(r"Overfull \\hbox \(([\d.]+)pt", log)]


def test_condensed_fukui_table(tmp_path):
    doc = layout.generate_empty_document("full")              # the page of the report
    with doc.create(Section("REACTIVITY")):
        # more than FUKUI_ALL_ATOMS atoms: with the sentence on the atoms listed
        n = reactivity.FUKUI_ALL_ATOMS + 5
        values = [0.0] * (n - 2) + [-0.3, 0.3]
        reactivity.render_fukui_table(doc, [6] * n, values, values, values, "Mulliken")
    assert "doi:10.1021/ja00279a008" in doc.dumps() and "standard deviation" in doc.dumps()
    assert overfull(doc, tmp_path) == []
