"""Snapshot comparison on another machine (audit point C2, 08/12/2026): environment keys listed in
QUCHEMREPORT_SNAPSHOT_IGNORE_ENV do not skip the comparison, and the numbers that differ are summed up."""
import pytest

from tests import snapshot


def test_ignored_keys_from_the_environment_variable(monkeypatch):
    monkeypatch.delenv(snapshot.IGNORE_ENV_VARIABLE, raising=False)
    assert snapshot.ignored_environment_keys() == set()
    monkeypatch.setenv(snapshot.IGNORE_ENV_VARIABLE, " libqmckl_sha256, libtrexio_sha256 ,")
    assert snapshot.ignored_environment_keys() == {"libqmckl_sha256", "libtrexio_sha256"}


def test_ignored_keys_do_not_count_as_environment_differences():
    ref = {"numpy": "2.3.5", "libqmckl_sha256": "aa", "libtrexio_sha256": "bb"}
    here = {"numpy": "2.3.5", "libqmckl_sha256": "cc", "libtrexio_sha256": "bb"}
    assert len(snapshot.environment_differences(ref, here)) == 1
    assert snapshot.environment_differences(ref, here, {"libqmckl_sha256"}) == []
    here["numpy"] = "2.4.0"
    assert [d.split(":")[0] for d in snapshot.environment_differences(ref, here, {"libqmckl_sha256"})] == ["numpy"]


def test_numeric_summary():
    a = {"x": [1.0, 2.0, {"y": 3.0}], "n": 5, "flag": True, "s": "abc"}
    b = {"x": [1.0, 2.000002, {"y": 2.97}], "n": 5, "flag": False, "s": "abd"}
    count, largest = snapshot.numeric_summary(a, b)
    assert count == 2 and largest == pytest.approx(0.03 / 3.0)
    assert snapshot.numeric_summary(a, a) == (0, 0.0)
