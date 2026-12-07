"""Condensed Fukui functions from Hirshfeld charges printed in only some of the logs.

Finding 1.4 of the review of 28/11/2026 (validation/revue_complete_20261128/JOURNAL.md): with
Hirshfeld charges in the reference but not in the single points of the ions (or the reverse),
data_enrichment.conceptual_dft.CDFT_indices subtracted an empty list from an array and the report
stopped ("engine error"). A condensed Fukui function needs the charges of both its logs: one that
cannot be computed is left empty, as when no log prints Hirshfeld charges.

The logs of tests/data print no Hirshfeld charges; the Mulliken charges of the same logs stand
in for them, so that the Hirshfeld values expected are the Mulliken ones, computed independently.
"""
import numpy as np
import pytest

from quchemreport.data_enrichment import conceptual_dft
from tests.helpers import read_steps


@pytest.fixture
def h2co():
    """Reference, anion (N+1 electrons) and cation (N-1) of formaldehyde, PBE0/6-31G(d)."""
    models = [read_steps(f"gaussian/h2co/{name}.log")[-1] for name in ("OPT", "SPplus", "SPminus")]
    ref = models[0]
    charge = lambda m: m.molecule.charge
    anion = next(m for m in models[1:] if charge(m) == charge(ref) - 1)
    cation = next(m for m in models[1:] if charge(m) == charge(ref) + 1)
    return ref, anion, cation


def mulliken(m):
    return np.array(m.results.wavefunction.Mulliken_partial_charges)


def give_hirshfeld(*models):
    for m in models:
        m.results.wavefunction.Hirshfeld_partial_charges = m.results.wavefunction.Mulliken_partial_charges


def test_no_hirshfeld_charges_anywhere(h2co):
    ref, anion, cation = h2co
    r = conceptual_dft.CDFT_indices(ref, anion, cation)
    assert len(r[9]) == 0 and len(r[10]) == 0 and len(r[11]) == 0
    np.testing.assert_allclose(r[6], mulliken(ref) - mulliken(anion))


def test_hirshfeld_charges_everywhere(h2co):
    ref, anion, cation = h2co
    give_hirshfeld(ref, anion, cation)
    r = conceptual_dft.CDFT_indices(ref, anion, cation)
    fplus, fminus = mulliken(ref) - mulliken(anion), mulliken(cation) - mulliken(ref)
    np.testing.assert_array_equal(r[9], fplus)
    np.testing.assert_array_equal(r[10], fminus)
    np.testing.assert_array_equal(r[11], fplus - fminus)


def test_hirshfeld_charges_in_the_reference_only(h2co):
    ref, anion, cation = h2co
    give_hirshfeld(ref)
    r = conceptual_dft.CDFT_indices(ref, anion, cation)          # stopped with a ValueError before
    assert len(r[9]) == 0 and len(r[10]) == 0 and len(r[11]) == 0
    assert r[2] is not None                                 # global indices still computed
    np.testing.assert_allclose(r[8], (mulliken(ref) - mulliken(anion)) - (mulliken(cation) - mulliken(ref)))


def test_hirshfeld_charges_for_f_minus_only(h2co):
    ref, anion, cation = h2co
    give_hirshfeld(ref, cation)
    r = conceptual_dft.CDFT_indices(ref, anion, cation)
    assert len(r[9]) == 0 and len(r[11]) == 0              # f+ and the dual descriptor need the anion
    np.testing.assert_array_equal(r[10], mulliken(cation) - mulliken(ref))
