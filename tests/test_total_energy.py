"""Total energy of the post-SCF methods (review finding 1.1, 02/12/2026).

The report showed the SCF energy of every log, without the correlation of MP2, coupled-cluster
and double-hybrid calculations (scanlog._total_energy). The expected values are read in the logs
themselves, not through cclib: the archive block of Gaussian (MP2=, CCSD(T)=), its "E(B2PLYP) ="
line for the double hybrids, and the FINAL SINGLE POINT ENERGY of ORCA (dispersion included).
The Gaussian double hybrids and the ORCA double hybrid with D3(BJ) need the lab's patched cclib
(cclib PR "Parse the total energy of double-hybrid functionals into mpenergies").
"""
import contextlib
import gzip
import io
import json
import os
import re

import cclib
import pytest
from pylatex import Section

from quchemreport.parser_engine import scanlog
from quchemreport.report_generator import wavefunction
from quchemreport.utility_services.computed_data import init_computed_data
from quchemreport.utility_services.log_data import LogData
from tests.datafiles import DATA, log


def printed_energy(relpath):
    """Final energy of the method printed by Gaussian 09 or ORCA 6.1 in tests/data/<relpath>."""
    with gzip.open(os.path.join(DATA, relpath + ".gz"), "rt") as fd:
        text = fd.read()
    final = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    if final:
        return float(final[-1])
    double_hybrid = re.findall(r"^ E2\(\S+\) =\s+\S+ E\(\S+\) =\s+(\S+)", text, re.M)
    if double_hybrid:
        return float(double_hybrid[-1].replace("D", "E"))
    archive = "".join(line.strip() for line in text.splitlines()[-200:])
    for key in ("CCSD(T)", "MP2", "HF"):      # HF last: an MP2 or CCSD(T) archive has HF= too
        values = re.findall(r"\\" + re.escape(key) + r"=(-?\d+\.\d+)", archive)
        if values:
            return float(values[-1])
    raise ValueError(f"no final energy in {relpath}")


def total_energy(relpath):
    data = cclib.parser.ccopen(log(relpath)).parse()
    with contextlib.redirect_stdout(io.StringIO()):
        data_json = json.loads(cclib.io.ccwrite(data, outputtype="cjson", returnstr=True))
    model = LogData()
    scanlog.wavefunction_results_subsection(model, data_json, data)
    return model.results.wavefunction.total_molecular_energy, model.results.wavefunction.total_energy_method


@pytest.mark.parametrize("relpath, method", [
    ("gaussian/postscf/MP2.log", "MP2"),
    ("gaussian/postscf/CCSD_T.log", "CCSD(T)"),
    ("gaussian/postscf/B2PLYP.log", "double hybrid"),
    ("gaussian/postscf/B2PLYP_D3BJ.log", "double hybrid"),
    ("orca6/postscf/RI_MP2.out", "MP2"),
    ("orca6/postscf/CCSD_T.out", "CCSD(T)"),
    ("orca6/postscf/B2PLYP.out", "double hybrid"),
    ("orca6/postscf/B2PLYP_D3BJ.out", "double hybrid"),
    ("orca6/functionals/SP_B2PLYP.out", "double hybrid"),
])
def test_total_energy_is_the_one_of_the_method(relpath, method):
    energy, found = total_energy(relpath)
    # the archive block of Gaussian has 7 decimals
    assert energy == pytest.approx(printed_energy(relpath), abs=1e-7)
    assert found == method


@pytest.mark.parametrize("relpath", ["orca6/functionals/SP_B3LYP_D3BJ.out", "gaussian/h2co/OPT.log"])
def test_scf_methods_keep_the_scf_energy(relpath):
    """Hybrid DFT: unchanged, cclib's properties.energy.total (dispersion included)."""
    data = cclib.parser.ccopen(log(relpath)).parse()
    with contextlib.redirect_stdout(io.StringIO()):
        data_json = json.loads(cclib.io.ccwrite(data, outputtype="cjson", returnstr=True))
    energy, method = total_energy(relpath)
    assert energy == data_json["properties"]["energy"]["total"] / 27.21138505   # cclib's factor
    assert method == "SCF"


def test_note_under_the_energy_table():
    cd = init_computed_data(3)
    cd.results.wavefunction.total_energy_method = ["SCF", "double hybrid", "CCSD(T)"]
    cd.comp_details.general.functional = ["PBE0", "B2PLYP", None]
    assert wavefunction.energy_method_note(cd, [0]) == ""
    note = wavefunction.energy_method_note(cd, [0, 1, 2])
    assert "double-hybrid functional (B2PLYP)" in note
    assert "Total energies are CCSD(T) energies" in note
    section = Section("x")
    section.append(note)
    assert "B2PLYP" in section.dumps()


@pytest.mark.parametrize("relpath, method", [
    ("orca6/postscf/HF.out", "SCF"),
    ("orca6/postscf/RI_MP2.out", "MP2"),
    ("orca6/postscf/CCSD_T.out", "CCSD(T)"),
    ("orca7/postscf/HF.out", "SCF"),
    ("orca7/postscf/MP2.out", "MP2"),
    ("orca7/postscf/RI_MP2.out", "MP2"),
    ("orca7/postscf/CCSD_T.out", "CCSD(T)"),
    ("orca7/postscf/B2PLYP.out", "double hybrid"),
    ("gaussian/postscf/HF.log", "SCF"),
    ("gaussian/postscf/MP2.log", "MP2"),
])
def test_whole_reading_of_logs_without_dft(relpath, method):
    """Audit F-ENG-1 (14/12/2026): the ORCA logs without DFT stopped scanlog.logfile_to_obj with a
    ValidationError (functional None), although the test above, which reads the energy section only, passed
    for them. The whole reading now gives the energy printed in the log, and no functional."""
    model = scanlog.logfile_to_obj(log(relpath))
    general, wavefunction_results = model.comp_details.general, model.results.wavefunction
    assert wavefunction_results.total_molecular_energy == pytest.approx(printed_energy(relpath), abs=1e-7)
    assert wavefunction_results.total_energy_method == method
    if method != "double hybrid":
        assert general.functional is None
