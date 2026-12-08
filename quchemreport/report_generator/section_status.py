"""Table "Status of the sections", before the provenance at the end of the report (audit point B3, the
maintainer's decisions of 08/12/2026: one status per section, with its reason, so that a reader sees what was
computed, approximate, unavailable with these logs, not requested in the YAML file, or stopped by an error,
without reading the log of the run). The statuses are recorded by data_enrichment.section_status.
"""
from pylatex import Section
from pylatex.utils import NoEscape, escape_latex

from quchemreport.data_enrichment.section_status import SECTIONS
from quchemreport.report_generator.layout import Xltabular


def section_status_rows(computed_data):
    """(title, status, reason) rows in the order of the report; the title only on the first row of a
    section; the log file before the reason when the status concerns one log."""
    by_section = {}
    for s in computed_data.derived.section_status or []:
        by_section.setdefault(s.section, []).append(s)
    rows = []
    for section, (title, _) in SECTIONS.items():
        for k, s in enumerate(by_section.get(section, [])):
            reason = s.reason or ""
            if s.log_file:
                reason = f"{s.log_file}: {reason}" if reason else s.log_file
            rows.append((title if k == 0 else "", s.status, reason))
    return rows


def fill_section_status_section(doc, computed_data):
    """Append the table (nothing when no status was recorded, as in some tests)."""
    rows = section_status_rows(computed_data)
    if not rows:
        return
    with doc.create(Section("Status of the sections")):
        doc.append(NoEscape(escape_latex(
            "computed: in the report; approximate: in the report, with the limit given; unavailable: not possible "
            "with these log files; not requested: switched off in the YAML file; failed: stopped by an error "
            "of QuChemReport (please report it).") + "\n"))
        # Log file names may break after "_" (as in the table of the log files)
        breakable = lambda text: NoEscape(escape_latex(text).replace(r"\_", r"\_\allowbreak{}"))
        spec = (r">{\hsize=0.9\hsize\raggedright\arraybackslash}X "
                r">{\hsize=0.5\hsize\raggedright\arraybackslash}X "
                r">{\hsize=1.6\hsize\raggedright\arraybackslash}X")
        with doc.create(Xltabular(spec)) as table:
            table.add_hline()
            table.add_row(["Section", "Status", "Reason"])
            table.add_hline()
            for title, status, reason in rows:
                table.add_row([title, status, breakable(reason)])
            table.add_hline()
