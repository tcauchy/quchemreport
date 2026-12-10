"""Manifest of the pictures (utility_services.picture_manifest, visualization_engine.written): the report
shows what the pictures stage drew, not what is on disk (audit point E1, commit 4/5, 10/12/2026)."""
from types import SimpleNamespace

import pytest
from PIL import Image
from pylatex import Section

from quchemreport.report_generator import wavefunction
from quchemreport.utility_services.errors import QuchemreportError
from quchemreport.utility_services.naming import mo_picture
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.utility_services.settings import DEFAULT_ISOVALUE_RULES, surface_colors
from quchemreport.visualization_engine import generate_visualization, written


def test_views_and_drawn():
    m = PictureManifest(DEFAULT_ISOVALUE_RULES, files=frozenset({"img-a.png", "img-a_cam2.png", "img-b.png"}))
    assert m.views("out/img-a.png") == ["img-a.png", "img-a_cam2.png"] and m.views("img-b.png") == ["img-b.png"]
    assert m.views("img-c.png") == [] and m.drawn("img-b.png") and not m.drawn("img-c.png")


def test_recording_only_inside_the_pictures_stage():
    written.record("/x/img-a.png")                       # outside: nothing recorded, no error
    with written.recording() as files:
        written.record("/x/img-a.png")
        written.record("/x/img-a.png")
        written.record("/x/img-a_overlay.png")
        written.forget("/x/img-a_overlay.png")
    assert files == ["img-a.png"]


def test_a_picture_drawn_but_missing_stops_with_its_name(tmp_path, monkeypatch):
    """Checked once at the end of the pictures stage (pdflatex would fail later, or the report would
    leave the picture out without a word)."""
    def draw(computed_data, config, flags, settings):
        Image.new("RGB", (10, 10), "white").save(tmp_path / "img-ok.png")
        written.record(str(tmp_path / "img-ok.png"))
        written.record(str(tmp_path / "img-lost.png"))   # announced, never written
        return {}
    monkeypatch.setattr(generate_visualization, "_draw_pictures", draw)
    data = SimpleNamespace(metadata=SimpleNamespace(output_dir=str(tmp_path) + "/"))
    settings = SimpleNamespace(images=SimpleNamespace(isovalues=DEFAULT_ISOVALUE_RULES))
    with pytest.raises(QuchemreportError, match="img-lost.png"):
        generate_visualization.generate_visualization(data, None, None, settings)


def test_a_stray_picture_in_the_folder_is_not_shown(tmp_path):
    """A picture left in the folder by another run (or by hand) is not in the manifest: not shown; until
    10/12/2026 the report tested the folder and would have shown it."""
    out = str(tmp_path) + "/"
    Image.new("RGB", (120, 120), "white").save(out + mo_picture(0, "homo"))
    data = SimpleNamespace(
        metadata=SimpleNamespace(ref_log_file_idx=0, log_files=["OPT.log"]),
        results=SimpleNamespace(wavefunction=SimpleNamespace(homo_indexes=[[7]], MO_energies=[None])),
        derived=SimpleNamespace(wavefunction=SimpleNamespace(MO_analysis=SimpleNamespace(
            MO_labels=[["homo"]], MO_indexes=[None], degenerate_groups=[None]))))
    section = Section("MO")
    assert not wavefunction.render_reference_MO_diagram(section, out, data, "full", colors=surface_colors(),
                                                        pictures=PictureManifest(DEFAULT_ISOVALUE_RULES))
    assert mo_picture(0, "homo") not in section.dumps()
