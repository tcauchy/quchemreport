"""MEP extrema stored as MEPExtremum (audit point E2, 08/12/2026): mep_surface computes dicts, as_extrema
converts the final list and refuses a key it does not know (a temporary key left by the computation)."""
import pytest

from quchemreport.data_enrichment import mep_surface
from quchemreport.utility_services.computed_data import MEPExtremum

BASE = {"kind": "min", "value": -0.05, "position": [0.0, 0.0, 1.0], "atom": 0, "atoms": [0], "distance": 1.0,
        "direction": [0.0, 0.0, 1.0], "prominence": 0.01, "group": 1, "multiplicity": 1}


def test_as_extrema():
    out = mep_surface.as_extrema([BASE, dict(BASE, kind="max", value=0.04, group=2, ring=True)])
    assert all(isinstance(e, MEPExtremum) for e in out)
    assert [(e.kind, e.group, e.ring) for e in out] == [("min", 1, False), ("max", 2, True)]
    assert out[0].value == -0.05 and out[0].position == [0.0, 0.0, 1.0]


def test_a_temporary_key_is_refused():
    with pytest.raises(ValueError, match="_group"):
        mep_surface.as_extrema([dict(BASE, _group=3)])
