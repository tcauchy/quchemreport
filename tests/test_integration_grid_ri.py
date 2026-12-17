"""DFT integration grid, RI approximation and auxiliary basis sets in the computational details (17/12/2026).

Shown, not compared (Thomas Cauchy, 14/12/2026). cclib gives them since its branch dft-grid-ri-metadata (PR #1988);
the row "Integration grid" existed before but read a key that cclib never wrote. Gaussian 09 does not print its
default grid: the report says so and does not infer the name.
"""
import pytest
from pylatex import Document

from quchemreport.parser_engine.scanlog import integration_grid_label
from quchemreport.report_generator import computational_details, export_json
from quchemreport.report_generator.computational_details import ri_label
from quchemreport.utility_services.computed_data import init_computed_data
from tests.helpers import read_steps

G09_DEFAULT = "Gaussian 09 default (not printed in the log)"
ORCA_DEFAULT = "Lebedev-302, OptM3 with GC (2021)"


def gaussian(**metadata):
    """cclib metadata of a Gaussian 09 DFT log without Int keyword."""
    return {"package": "Gaussian", "package_version": "2009+D.01", "methods": ["DFT"], "functional": "PBE1PBE",
            "routes": [{3: {5: 1, 6: 6}}], **metadata}


@pytest.mark.parametrize("metadata, label", [
    (gaussian(), G09_DEFAULT),
    (gaussian(dft_grid="ultrafine", routes=[{3: {75: -5}}]), "UltraFine"),
    (gaussian(dft_grid=(99, 590), routes=[{3: {75: 99590}}]), "99 radial shells, 590 angular points"),
    (gaussian(dft_grid="-96032", routes=[{3: {75: -96032}}]), "-96032"),
    (gaussian(routes=[{3: {75: -5}}]), None),                       # grid asked, not read by an older cclib: no claim
    ({k: v for k, v in gaussian().items() if k != "routes"}, None),
    (gaussian(methods=["HF"], functional=None), None),
    (gaussian(functional="PM6"), None),                             # cclib calls the semiempirical methods DFT
    ({"package": "ORCA", "methods": ["DFT"]}, None),
    ({"package": "ORCA", "methods": ["DFT"], "dft_grid": ORCA_DEFAULT}, ORCA_DEFAULT),
])
def test_integration_grid_label(metadata, label):
    assert integration_grid_label(metadata) == label


@pytest.mark.parametrize("ri, package, label", [
    (None, "orca", None),
    ({"J": "RI", "K": "COSX"}, "orca", "RIJCOSX"),
    ({"J": "RI", "K": "RI"}, "orca", "RIJK"),
    ({"J": "RI"}, "orca", "RI-J"),
    ({"J": "RI"}, "gaussian", "density fitting (Coulomb)"),
    ({"C": "RI"}, "orca", "RI for the correlation"),
    ({"J": "RI", "K": "COSX", "C": "RI"}, "orca", "RIJCOSX; RI for the correlation"),
])
def test_ri_label(ri, package, label):
    assert ri_label(ri, package) == label


@pytest.mark.parametrize("log, solver, grid, ri, auxiliary", [
    ("gaussian/h2co/OPT.log", "gaussian", G09_DEFAULT, None, None),
    ("gaussian/postscf/MP2.log", "gaussian", None, None, None),
    ("orca6/h2co/SPplus.out", "orca", ORCA_DEFAULT, {"J": "RI", "K": "COSX"}, ["def2/J"]),
    ("orca6/postscf/RI_MP2.out", "orca", None, {"C": "RI"}, ["def2-SVP/C"]),
    ("orca7/postscf/B2PLYP.out", "orca", ORCA_DEFAULT, {"J": "RI", "K": "COSX", "C": "RI"}, ["def2/J", "def2-SVP/C"]),
])
def test_read_in_the_logs(log, solver, grid, ri, auxiliary):
    general = read_steps(log, solver)[-1].comp_details.general
    assert (general.integration_grid, general.ri, general.auxiliary_basis_sets) == (grid, ri, auxiliary)


def test_step_after_a_link1_has_the_version_of_its_file(tmp_path):
    """Gaussian prints its version in the first step only: one grid in the report, not two."""
    from quchemreport.config.config import Config
    from quchemreport.parser_engine.scanlog import process_logfile_list
    from tests.helpers import report_config
    config = Config(**report_config([{"path": "gaussian/hcn_ts/OPT_FREQ.log", "type": ["opt", "freq"], "reference": True}]))
    _, models = process_logfile_list(config, log_storage_path=str(tmp_path))
    assert [m.comp_details.general.integration_grid for m in models] == [G09_DEFAULT] * 2


def computed(grids, ri, auxiliary, package="orca"):
    cd = init_computed_data(len(grids))
    cd.metadata.log_files = [f"log{i}.out" for i in range(len(grids))]
    cd.metadata.ref_log_file_idx = 0
    general = cd.comp_details.general
    general.package, general.integration_grid, general.ri, general.auxiliary_basis_sets = package, grids, ri, auxiliary
    return cd


def section(cd):
    doc = Document()
    computational_details.fill_computational_details_section(doc, cd)
    return doc.dumps()


def test_rows_of_the_table():
    cd = computed([ORCA_DEFAULT] * 2, [{"J": "RI", "K": "COSX"}] * 2, [["def2/J", "def2-SVP/C"]] * 2)
    tex = section(cd).replace("{-}", "-")
    for text in ("Integration grid&" + ORCA_DEFAULT, "RI approximation&RIJCOSX", "Auxiliary basis set&def2/J, def2-SVP/C"):
        assert text in tex
    entry = export_json.results(cd, warnings=[])["logs"][0]
    assert entry["integration_grid"] == ORCA_DEFAULT and entry["ri"] == {"J": "RI", "K": "COSX"}
    assert entry["auxiliary_basis_sets"] == ["def2/J", "def2-SVP/C"]


def test_different_grids_are_shown_with_their_logs():
    tex = section(computed(["UltraFine", G09_DEFAULT], [None] * 2, [None] * 2, package="gaussian"))
    assert "UltraFine" in tex and "Gaussian 09 default" in tex and "log0.out" in tex and "log1.out" in tex
    assert "RI approximation" not in tex and "Auxiliary basis" not in tex       # no row without a value
