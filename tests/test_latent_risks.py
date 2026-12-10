"""Small latent risks of finding 1.13 of the review of 28/11/2026 (JOURNAL.md): none changes
a report made today, each would have given a wrong text or value in an unusual case.
"""
import contextlib
import io
import json

import cclib
import numpy as np
from PIL import Image
from pylatex import Section

from quchemreport.data_enrichment.mep_surface import MEP_SURFACE_ISOVALUE
from quchemreport.parser_engine import scanlog
from quchemreport.report_generator import wavefunction
from quchemreport.utility_services.computed_data import init_computed_data
from quchemreport.utility_services.log_data import LogData
from tests.datafiles import log

EV_PER_HARTREE = 27.21138505        # cclib's factor (cclib.parser.utils.convertor), used by scanlog._hartree


def test_mep_caption_gives_the_isovalue_of_the_picture(tmp_path, monkeypatch):
    """The picture is drawn on MEP_SURFACE_ISOVALUE (0.001); without a stored isovalue the
    caption said 0.002, the isovalue used before November 2026."""
    Image.new("RGB", (40, 40), "white").save(tmp_path / "img-log1-MEP.png")
    cd = init_computed_data(1)
    cd.metadata.ref_log_file_idx = 0
    cd.molecule.atoms_Z = [[1]]
    section = Section("MEP")
    from quchemreport.utility_services.picture_manifest import PictureManifest
    from quchemreport.utility_services.settings import DEFAULT_ISOVALUE_RULES
    wavefunction.render_reference_MEP_maps(section, str(tmp_path) + "/", cd, "full",
                                           pictures=PictureManifest(DEFAULT_ISOVALUE_RULES, files=frozenset({"img-log1-MEP.png"})))
    # with the reference of the 0.001 contour since 08/12/2026 (audit point A4 e)
    assert f"({MEP_SURFACE_ISOVALUE:g} e{{-}}/bohr3 of Bader et al., J. Am. Chem. Soc. 1987" in section.dumps()
    assert "doi:10.1021/ja00260a006" in section.dumps()


def parsed(relpath):
    data = cclib.parser.ccopen(log(relpath)).parse()
    with contextlib.redirect_stdout(io.StringIO()):
        return data, json.loads(data.writejson())


def test_energies_in_hartree(h2co=("gaussian/h2co/OPT.log")):
    data, data_json = parsed(h2co)
    model = LogData()
    scanlog.molecule_section(model, data_json, data)
    scanlog.wavefunction_results_subsection(model, data_json, data)
    assert model.molecule.starting_energy == data_json["optimization"]["scf"]["scf energies"][0] / EV_PER_HARTREE
    assert model.results.wavefunction.total_molecular_energy == data_json["properties"]["energy"]["total"] / EV_PER_HARTREE


def test_missing_energies_give_none_not_a_crash_or_ev():
    data, data_json = parsed("gaussian/h2co/OPT.log")
    del data_json["optimization"]                     # stopped the reading (KeyError) before
    del data_json["properties"]["energy"]
    model = LogData()
    scanlog.molecule_section(model, data_json, data)
    scanlog.wavefunction_results_subsection(model, data_json, data)
    assert model.molecule.starting_energy is None
    assert model.results.wavefunction.total_molecular_energy is None
    assert np.isfinite(model.molecule.starting_nuclear_repulsion)
