"""Portable mode of the snapshot comparison (tests/snapshot.py; audit point 4, approved by Thomas Cauchy
on 10-11/12/2026, validation/audits_20261206/point_tolerance/PLAN.md).

The real values are those of the runs of 9e549c1 on the cluster and on Debian 13 (Thomas's office
computer, 10/12/2026, validation/audits_20261206/point_debian13): rounding differences must pass, the
noise centre of the zero transition density of O2 T3 (the defect fixed by 477f2c7) must not."""
import numpy as np
import pytest
from PIL import Image

from tests import snapshot

DIPOLE = ".computed_data.derived.excited_states.transition_dipoles[2][0].grid[0]"
CENTRE = ".computed_data.derived.excited_states.transition_dipoles[2][2].centre.values[0]"
DUAL_MIN = ".computed_data.derived.reactivity.fukui_functions.dual_descriptor.voxels.min"


def test_quantity_ignores_the_indices():
    assert snapshot.quantity(DIPOLE) == ".computed_data.derived.excited_states.transition_dipoles[*][*].grid[*]"


def test_mode_from_the_environment(monkeypatch):
    monkeypatch.delenv(snapshot.MODE_VARIABLE, raising=False)
    assert snapshot.snapshot_mode() == "strict"
    monkeypatch.setenv(snapshot.MODE_VARIABLE, "portable")
    assert snapshot.snapshot_mode() == "portable"
    monkeypatch.setenv(snapshot.MODE_VARIABLE, "loose")
    with pytest.raises(ValueError):
        snapshot.snapshot_mode()


def test_scales_come_from_every_case():
    scales = snapshot.reference_scales()
    # grid dipoles of allowed transitions set the scale of the quantity (O2 alone: noise for T3)
    assert scales[snapshot.quantity(DIPOLE)] > 1e-3
    assert scales[snapshot.quantity(CENTRE)] > 0.1          # centres: molecular size, bohr


def test_rounding_on_debian_passes_and_the_noise_centre_fails():
    scales = snapshot.reference_scales()
    # zero by symmetry (forbidden O2 T1 x component): relative difference 1.5, rounding
    assert snapshot.same_within_scale(DIPOLE, -6.31208952293909e-20, 1.2249112856833974e-19, scales)
    # largest rounding difference measured (2.7e-13 of the scale), HCFClBr
    assert snapshot.same_within_scale(DUAL_MIN, -0.8507216144271297, -0.8507216144269023, scales)
    # centre of a transition density made of noise: cluster vs Debian 13, 9e549c1 (fixed by 477f2c7)
    assert not snapshot.same_within_scale(CENTRE, -0.000657687841950082, 0.00043675735001790747, scales)
    assert snapshot.same_within_scale(".n[0]", 3, 3, scales) and not snapshot.same_within_scale(".n[0]", 3, 4, scales)


def test_differences_strict_and_portable():
    ref = {"x": [1.0, 2e-19], "grid": {"ndarray": [100], "dtype": "float64", "sha256": "a" * 64,
                                      "sum": 6.3e-16, "abs_sum": 2.5, "min": -0.1, "max": 0.1}}
    run = {"x": [1.0 + 1e-14, -6e-20], "grid": {**ref["grid"], "sha256": "b" * 64, "sum": -7.2e-16}}
    scales = {".x[*]": 1.0}
    assert len(snapshot.differences(ref, run)) == 4                 # strict: every bit
    assert snapshot.differences(ref, run, scales=scales) == []      # portable: rounding
    run["x"][0] = 1.001
    run["grid"]["max"] = 0.2
    found = snapshot.differences(ref, run, scales=scales)
    assert [d.split(":")[0] for d in found] == [".grid.max", ".x[0]"]
    run["grid"]["sum"] = 1e-8                                       # beyond 1e-9 of abs_sum 2.5
    assert ".grid.sum" in [d.split(":")[0] for d in snapshot.differences(ref, run, scales=scales)]


def _png(path, pixels):
    Image.fromarray(pixels.astype(np.uint8)).save(path)
    return str(path)


def test_pixel_share(tmp_path):
    base = np.full((100, 100, 3), 200)
    a = _png(tmp_path / "a.png", base)
    one = base.copy()
    one[:1, :, 0] = 160                       # 1 % of the pixels, by 40/255: rounding-level noise
    three = base.copy()
    three[:3, :, 1] = 0                       # 3 %: a real change
    assert snapshot.pixel_share(a, _png(tmp_path / "one.png", one)) == pytest.approx(0.01)
    assert snapshot.pixel_share(a, _png(tmp_path / "three.png", three)) == pytest.approx(0.03)
    assert 0.01 <= snapshot.PIXEL_SHARE < 0.03
    assert snapshot.pixel_share(a, _png(tmp_path / "small.png", base[:50])) == 1.0


def test_check_pictures(tmp_path, monkeypatch):
    monkeypatch.setenv(snapshot.PICTURES_VARIABLE, str(tmp_path))
    _, _, _, files = snapshot.load_reference("hcn_ts")
    pictures = [rel for rel, digest in files.items() if snapshot.is_picture_hash(rel, digest)]
    assert pictures
    assert len(snapshot.check_pictures(["hcn_ts"])) == len(pictures)          # none there: all missing
    (tmp_path / "hcn_ts" / pictures[0]).parent.mkdir(parents=True)
    (tmp_path / "hcn_ts" / pictures[0]).write_bytes(b"not the picture")
    assert f"hcn_ts/{pictures[0]}: another picture than the snapshot's" in snapshot.check_pictures(["hcn_ts"])
