"""White border of the pictures cut in the report, the same for all the cells of a grid
(layout.trim_option).

Moved from tests/test_report_review_27.py (review of the acetone POV-Ray report, 27/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
import numpy as np


def white_picture(path, box, size=(1200, 1200), dpi=None):
    from PIL import Image
    im = Image.new("RGB", size, "white")
    im.paste((0, 128, 128), box)
    im.save(path, dpi=dpi) if dpi else im.save(path)


def test_trim_option_cuts_the_common_white_border(tmp_path, monkeypatch):
    from quchemreport.report_generator import layout
    white_picture(tmp_path / "a.png", (100, 300, 1100, 900))
    white_picture(tmp_path / "b.png", (200, 250, 1000, 800))
    m = layout.TRIM_MARGIN * 1200
    # union 100-1100 x 250-900; trim = left bottom right top, in bp (72 dpi without pHYs)
    expected = [100 - m, 1200 - 900 - m, 1200 - 1100 - m, 250 - m]
    option = layout.trim_option(["a.png", "b.png"], str(tmp_path))
    assert option.startswith(",trim=") and option.endswith(",clip")
    values = [float(v[:-2]) for v in option[len(",trim="):-len(",clip")].split()]
    assert np.allclose(values, expected, atol=0.1)
    assert np.isclose(layout.trimmed_ratio(["a.png", "b.png"], str(tmp_path)), (650 + 2 * m) / (1000 + 2 * m))


def test_trim_option_uses_the_resolution_and_skips_unreadable(tmp_path, monkeypatch):
    from quchemreport.report_generator import layout
    white_picture(tmp_path / "hd.png", (0, 600, 1200, 1200), dpi=(144, 144))
    values = [float(v[:-2]) for v in layout.trim_option(["hd.png"], str(tmp_path))[len(",trim="):-len(",clip")].split()]
    assert np.allclose(values, [0, 0, 0, (600 - layout.TRIM_MARGIN * 1200) / 2], atol=0.1)
    assert layout.trim_option(["missing.png"], str(tmp_path)) == ""
    white_picture(tmp_path / "small.png", (0, 0, 10, 10), size=(100, 100))
    assert layout.trim_option(["hd.png", "small.png"], str(tmp_path)) == ""     # different sizes
