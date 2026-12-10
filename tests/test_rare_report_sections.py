"""Report sections that no test case produces (coverage of 06/12/2026, audit point E4, point 5),
checked on synthetic data (Thomas Cauchy's decision of 07/12/2026): the stand-ins carry only the
fields the renderers read.

- additional topology: a model whose bonds differ from the reference gets its own picture;
- computational details that differ between the logs: each value in bold with its logs, the
  value of the reference first;
- unrestricted orbitals with the alpha picture only (or the beta one only): the cell says which;
- MEP without extremum standing out: the caption says so.
"""
from types import SimpleNamespace

from PIL import Image
from pylatex import Document, Section

from quchemreport.utility_services.settings import surface_colors
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.utility_services.settings import DEFAULT_ISOVALUE_RULES
from quchemreport.report_generator import layout, molecule, wavefunction
from quchemreport.utility_services.naming import mep_picture, mo_picture, topology_picture


# Default iso-value rules, no picture drawn: the captions give the rule only
NO_PICTURES = PictureManifest(DEFAULT_ISOVALUE_RULES)

def picture(path):
    Image.new("RGB", (120, 120), "white").save(path)


def test_additional_topology_section(tmp_path):
    """Logs 0-1 share the bonds of the reference, log 2 has others: one more picture, for it."""
    out = str(tmp_path) + "/"
    picture(out + topology_picture(2))
    data = SimpleNamespace(
        metadata=SimpleNamespace(ref_log_file_idx=0, output_dir=out, log_files=["OPT.log", "TD.log", "OPT_ES1.log"]),
        derived=SimpleNamespace(molecule=SimpleNamespace(topology_groups=[[0, 1], None, [2]])))
    doc = Document()
    molecule.fill_additional_molecule_representations_section(
        doc, data, pictures=PictureManifest(DEFAULT_ISOVALUE_RULES, files=frozenset({topology_picture(2)})))
    tex = doc.dumps()
    assert "ADDITIONAL MOLECULE REPRESENTATION" in tex
    assert topology_picture(2) in tex and "(Source: OPT\\_ES1.log)" in tex
    assert topology_picture(0) not in tex


def test_no_additional_topology_when_all_share_the_reference():
    data = SimpleNamespace(metadata=SimpleNamespace(ref_log_file_idx=0, output_dir="", log_files=["a", "b"]),
                           derived=SimpleNamespace(molecule=SimpleNamespace(topology_groups=[[0, 1], None])))
    doc = Document()
    molecule.fill_additional_molecule_representations_section(doc, data, pictures=NO_PICTURES)
    assert "ADDITIONAL" not in doc.dumps()


class Table:
    """Stand-in of a pylatex table: the rows given to add_row."""
    def __init__(self):
        self.rows = []

    def add_row(self, row):
        self.rows.append(row)


def test_values_that_differ_between_logs_are_grouped():
    table = Table()
    layout.render_grouped_values_with_logs(table, "Functional", ["PBE0", "B3LYP", "PBE0", None],
                                           ["a.log", "b.log", "c.log", "d.log"], ref_id=1, table_col=2)
    assert str(table.rows[0][1]) == r"\textbf{B3LYP} (b.log); \textbf{PBE0} (a.log, c.log)"
    assert table.rows[1] == ["", ""]                          # blank row after a group
    one = Table()
    layout.render_grouped_values_with_logs(one, "Functional", ["PBE0", "PBE0"], ["a", "b"], 0, 2)
    assert one.rows == [["Functional", "PBE0"]]


def unrestricted(out, present):
    """Unrestricted reference with the pictures of HOMO alpha / beta listed in present."""
    for label in present:
        picture(out + mo_picture(0, label))
    return SimpleNamespace(
        metadata=SimpleNamespace(ref_log_file_idx=0, log_files=["OPT.log"]),
        results=SimpleNamespace(wavefunction=SimpleNamespace(homo_indexes=[[7, 6]], MO_energies=[None])),
        derived=SimpleNamespace(wavefunction=SimpleNamespace(MO_analysis=SimpleNamespace(
            MO_labels=[[["homo_alpha"], ["homo_beta"]]], MO_indexes=[None], degenerate_groups=[None]))))


def test_unrestricted_orbital_with_one_spin_picture(tmp_path):
    for present, expected in ((["homo_alpha"], r"HOMO ($\alpha$)"), (["homo_beta"], r"HOMO ($\beta$)")):
        out = str(tmp_path / present[0]) + "/"
        (tmp_path / present[0]).mkdir()
        section = Section("MO")
        # the pictures stage announces what it drew (PictureManifest, audit point E1, 10/12/2026)
        drawn = PictureManifest(DEFAULT_ISOVALUE_RULES, files=frozenset(mo_picture(0, p) for p in present))
        assert wavefunction.render_reference_MO_diagram(section, out, unrestricted(out, present), "full",
                                                        colors=surface_colors(), pictures=drawn)
        tex = section.dumps()
        assert expected in tex and mo_picture(0, present[0]) in tex


def test_mep_without_extremum_says_so(tmp_path):
    out = str(tmp_path) + "/"
    picture(out + mep_picture(0))
    data = SimpleNamespace(
        metadata=SimpleNamespace(ref_log_file_idx=0, log_files=["OPT.log"]),
        derived=SimpleNamespace(wavefunction=SimpleNamespace(MEP_maps=SimpleNamespace(
            surface_isovalue=0.001, surface_extrema=[], color_range=None))))
    section = Section("MEP")
    assert wavefunction.render_reference_MEP_maps(section, out, data, "full",
                                                  pictures=PictureManifest(DEFAULT_ISOVALUE_RULES,
                                                                           files=frozenset({mep_picture(0)})))
    tex = section.dumps()
    assert "No local extremum of the MEP standing out by more than 0.5 kcal/mol" in tex
    assert "Numbered spheres" not in tex


def test_geometry_groups_reference_first():
    """data_enrichment.molecule.geometry_groups (in the report until 10/12/2026, audit point E1): models
    with the same geometry within SAME_GEOMETRY_TOL (5e-4 A, 4 printed decimals) share one table, the
    group of the reference first; a model without geometry is left out."""
    from quchemreport.data_enrichment.molecule import SAME_GEOMETRY_TOL, geometry_groups
    from quchemreport.utility_services.computed_data import init_computed_data
    data = init_computed_data(4)
    data.metadata.ref_log_file_idx = 2
    a = [0.0, 0.0, 0.0, 0.0, 0.0, 1.2]
    data.results.geometry.elements_3D_coords = [a, [0.0, 0.0, 0.0, 0.0, 0.0, 1.2 + 0.9 * SAME_GEOMETRY_TOL],
                                                [0.0, 0.0, 0.0, 0.0, 0.0, 1.3], None]
    data.molecule.atoms_Z = [[8, 8]] * 3 + [None]
    geometry_groups(data)
    assert data.derived.molecule.geometry_groups == [[2], [0, 1]]
