"""Last section of the report: its provenance (utility_services.provenance.run_provenance).

The maintainer's decisions of 06/12/2026 (audit point B1): every report ends with the QuChemReport
commit, the date and the versions of the modules, cclib with the short hash of its sources (its
version number does not identify the patched cclib of the laboratory); a full report adds the
complete hashes (cclib sources, QMCkl and TREXIO libraries), the threads and the SHA-256 of every log
file and of the YAML file, so that the report can be traced to its inputs.

The section is written between the LaTeX comments PROVENANCE_BEGIN and PROVENANCE_END: the snapshot
tests leave it out (it changes at every run), tests/test_provenance.py checks it.
"""
from pylatex import Itemize, NoEscape, Section

from quchemreport.utility_services.provenance import SHORT_HASH

PROVENANCE_BEGIN = "% quchemreport provenance begin"
PROVENANCE_END = "% quchemreport provenance end"


def fill_provenance_section(doc, computed_data, report_type):
    """Append the provenance section (nothing when the run has no provenance, as in some tests)."""
    prov = computed_data.metadata.provenance
    if not prov:
        return
    full = report_type == "full"
    doc.append(NoEscape(PROVENANCE_BEGIN))
    with doc.create(Section("Provenance")):
        with doc.create(Itemize()) as items:
            items.add_item(f"QuChemReport {prov['quchemreport']}, run on {prov['date']}.")
            cclib_hash = prov["cclib_sources_sha256"] if full else prov["cclib_sources_sha256"][:SHORT_HASH]
            items.add_item(f"cclib {prov['cclib']}, sources sha256 {cclib_hash}.")
            items.add_item("Python " + prov["python"] + "; " + "; ".join(f"{k} {v}" for k, v in prov["modules"].items())
                           + f"; pictures: {prov['renderer']}.")
            if full:
                items.add_item("Libraries: " + "; ".join(f"{k} {v}" for k, v in prov["libraries"].items())
                               + f"; BLAS: {', '.join(prov['blas']) if isinstance(prov['blas'], list) else prov['blas']}.")
                items.add_item("Threads: " + "; ".join(f"{k} {v}" for k, v in prov["threads"].items()) + ".")
                if prov["yaml"]:
                    items.add_item(f"YAML file {prov['yaml']['file']} (copied beside the report), sha256 {prov['yaml']['sha256']}.")
                for log in prov["logs"]:
                    items.add_item(f"Log file {log['file']}: {log['bytes']} bytes, sha256 {log['sha256']}.")
    doc.append(NoEscape(PROVENANCE_END))
