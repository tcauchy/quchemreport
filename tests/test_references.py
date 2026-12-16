"""Bibliography: docs/references.md (use and checks of each paper) and docs/references.bib (BibTeX) hold the same DOIs, and
every DOI cited by the code or the documentation is in them (audit recommendation 7, 16/12/2026).

Run (see tests/README.md): tests/run_tests.sh -k references
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOI = re.compile(r"10\.\d{4,5}/[A-Za-z0-9./()_-]*[A-Za-z0-9]")


def dois(path):
    return {d.lower() for d in DOI.findall(path.read_text(encoding="utf-8"))}


def test_bibtex_and_bibliography_have_the_same_papers():
    assert dois(ROOT / "docs/references.bib") == dois(ROOT / "docs/references.md")


def test_bibtex_entries_are_complete_and_unique():
    text = (ROOT / "docs/references.bib").read_text(encoding="utf-8")
    keys = re.findall(r"^@\w+\{(\w+),$", text, re.M)
    assert len(keys) == len(set(keys)) == len(re.findall(r"^  doi = ", text, re.M)) >= 40
    articles = re.findall(r"^@article\{.*?^\}$", text, re.M | re.S)
    for entry in articles:
        assert all(f"\n  {field} = {{" in entry for field in ("author", "title", "journal", "year", "volume", "pages")), entry


def test_cited_papers_are_in_the_bibliography():
    known = dois(ROOT / "docs/references.md")
    cited = {p: dois(p) - known for folder in ("quchemreport", "docs") for suffix in ("*.py", "*.md")
             for p in (ROOT / folder).rglob(suffix)}
    assert not {str(p.relative_to(ROOT)): sorted(d) for p, d in cited.items() if d}
