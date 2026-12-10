"""Provenance of a report (audit point B1, the maintainer's decisions of 06/12/2026).

Every report ends with the QuChemReport commit, the date, the versions of the modules and cclib with
the short hash of its sources; a full report adds the complete hashes, the threads and the SHA-256 of
every log and of the YAML file; quchemreport.log starts with all of it; the YAML file is copied beside
the report. The snapshot tests leave the provenance out (tests/snapshot.py), these tests check it.
"""
import hashlib
import os
import re
import subprocess
import sys
from types import SimpleNamespace

import pytest
import yaml
from pylatex import Document

from quchemreport.report_generator.provenance import PROVENANCE_BEGIN, PROVENANCE_END, fill_provenance_section
from quchemreport.utility_services import provenance
from tests.datafiles import log
from tests.helpers import ROOT, WITHOUT_PICTURES, report_config
from tests.snapshot import drop_provenance, without_provenance

LOGS = ["gaussian/h2co/OPT.log", "gaussian/h2co/TD.log"]


def sha(path):
    with open(path, "rb") as fd:
        return hashlib.sha256(fd.read()).hexdigest()


@pytest.fixture(scope="module")
def prov(tmp_path_factory):
    yaml_path = tmp_path_factory.mktemp("yaml") / "report.yaml"
    yaml_path.write_text("logfiles: []\n")
    return provenance.run_provenance([log(p) for p in LOGS], str(yaml_path), 4, None)


def test_run_provenance_identifies_the_inputs(prov):
    assert [entry["sha256"] for entry in prov["logs"]] == [sha(log(p)) for p in LOGS]
    assert prov["logs"][0]["bytes"] == os.path.getsize(log(LOGS[0]))
    assert prov["yaml"]["file"] == "report.yaml" and len(prov["yaml"]["sha256"]) == 64
    assert prov["threads"]["resources.nproc"] == 4 and prov["renderer"].startswith("VTK")
    assert re.fullmatch(r"[0-9a-f]{12}( \+ uncommitted changes)?|unknown \(not a git checkout\)", prov["quchemreport"])
    assert len(prov["cclib_sources_sha256"]) == 64 and "rdkit" in prov["modules"]


def test_log_text_has_everything(prov):
    text = provenance.as_text(prov)
    assert all(entry["sha256"] in text for entry in prov["logs"]) and prov["cclib_sources_sha256"] in text


def latex(prov, report_type):
    doc = Document()
    fill_provenance_section(doc, SimpleNamespace(metadata=SimpleNamespace(provenance=prov)), report_type)
    return doc.dumps()


@pytest.mark.parametrize("report_type", ["si", "text"])
def test_short_provenance_in_every_report(prov, report_type):
    tex = latex(prov, report_type)
    short = prov["cclib_sources_sha256"][:provenance.SHORT_HASH]
    assert "Provenance" in tex and prov["quchemreport"] in tex and short in tex   # cclib short hash always
    assert prov["cclib_sources_sha256"] not in tex and prov["logs"][0]["sha256"] not in tex


def test_full_provenance_in_a_full_report(prov):
    tex = latex(prov, "full")
    assert all(entry["sha256"] in tex for entry in prov["logs"]) and prov["yaml"]["sha256"] in tex
    assert prov["cclib_sources_sha256"] in tex and "Threads" in tex


def test_snapshots_leave_the_provenance_out(prov):
    with_section, without = latex(prov, "full"), latex(None, "full")
    assert PROVENANCE_BEGIN in with_section and PROVENANCE_END in with_section
    assert without_provenance(with_section) == without
    values = {"__class__": "ComputedData", "metadata": {"__class__": "Metadata", "provenance": {"date": "x"}, "log_files": []}}
    assert drop_provenance(values) == {"__class__": "ComputedData", "metadata": {"__class__": "Metadata", "log_files": []}}


@pytest.mark.slow
def test_report_folder_has_the_yaml_and_the_log_starts_with_the_provenance(tmp_path):
    # a short run without pictures (verbosity text until it was removed, 10/12/2026)
    cfg = report_config([{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True}], **WITHOUT_PICTURES)
    cfg["output"]["output_path"] = str(tmp_path / "output")
    (tmp_path / "report.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    proc = subprocess.run([sys.executable, os.path.join(ROOT, "cli.py"), "-c", "report.yaml"], cwd=tmp_path,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                          env={**os.environ, "PYTHONPATH": ROOT + os.pathsep + os.environ.get("PYTHONPATH", "")})
    assert proc.returncode == 0, proc.stdout[-2000:]
    folder = tmp_path / "output" / cfg["output"]["molecule_designated_name"]
    assert (folder / "report.yaml").read_bytes() == (tmp_path / "report.yaml").read_bytes()
    text = (folder / "quchemreport.log").read_text()
    head = text[:text.find("Parsing input files")]
    assert "Provenance of this run" in head and sha(log("gaussian/h2co/OPT.log")) in head
    tex = next(folder.glob("*.tex")).read_text()
    assert "Provenance" in tex and PROVENANCE_BEGIN in tex


def test_yaml_kept_in_the_report_folder_is_not_copied_onto_itself(tmp_path):
    from quchemreport.execution_engine.engine import copy_yaml
    (tmp_path / "report.yaml").write_text("a: 1\n")
    assert copy_yaml(str(tmp_path / "report.yaml"), str(tmp_path)) == str(tmp_path / "report.yaml")
    other = tmp_path / "out"
    other.mkdir()
    assert (other / "report.yaml").read_text() == "a: 1\n" if copy_yaml(str(tmp_path / "report.yaml"), str(other)) else False
