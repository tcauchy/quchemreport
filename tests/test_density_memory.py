"""Memory of the density differences and transition densities (17/12/2026).

Both are sums over orbitals (qmckl_backend.Wavefunction.weighted_products), up to 40 per state when the log prints
every amplitude. They were made after all the orbitals had been put on the grid: 13.5 GiB for three states of camphor,
2.55 GiB with the sum made chunk by chunk of the grid. The change is of memory only: the values must be the same bits
as the sum over the whole grid, written here as it was before.

Data: gaussian/h2co/TD_full (IOp(9/40=4): all the X and Y amplitudes).

Run (see tests/README.md): tests/run_tests.sh -k density_memory
"""
import tracemalloc

import numpy as np
import pytest

from quchemreport.data_enrichment import qmckl_backend, transition_densities
from tests.helpers import read_steps

STEP = 0.15


@pytest.fixture(scope="module")
def h2co():
    m = read_steps("gaussian/h2co/TD_full.log", "gaussian")[-1]
    es = m.results.excited_states
    wf = qmckl_backend.Wavefunction(m, nproc=4)
    grid = wf.grid(STEP)
    assert grid[0].size > 2 * qmckl_backend.POINT_CHUNK, "the grid must be cut in several chunks"
    return m, es.et_transitions[0], es.et_deexcitations[0], wf, grid


def test_difference_density_same_bits(h2co):
    """Attachment minus detachment: the squares of the orbitals."""
    m, x, y, wf, grid = h2co
    attach, detach = transition_densities.attachment_detachment(x, y, m.results.wavefunction.MO_coefs)
    weights = np.array([w for w, _ in attach] + [-w for w, _ in detach])
    orbitals = wf.orbitals(np.array([r for _, r in attach] + [r for _, r in detach]), *grid)
    expected = np.einsum("k,kxyz->xyz", weights, orbitals ** 2)
    assert np.array_equal(transition_densities.difference_density(m, x, y, grid[0], STEP, 4), expected)


def test_transition_density_same_bits(h2co):
    """Products hole x electron."""
    m, x, y, wf, grid = h2co
    pairs = transition_densities.transition_orbital_pairs(x, y, m.results.wavefunction.MO_coefs)
    n = len(pairs)
    orbitals = wf.orbitals(np.array([h for _, h, _ in pairs] + [e for _, _, e in pairs]), *grid)
    expected = np.einsum("k,kxyz->xyz", np.array([v for v, _, _ in pairs]), orbitals[:n] * orbitals[n:])
    expected = expected * transition_densities.transition_density_factor(x)
    assert np.array_equal(transition_densities.transition_density(m, x, y, grid[0], STEP, 4), expected)


def test_density_memory_does_not_grow_with_the_orbitals(h2co):
    """The arrays of numpy at the peak: the same for 10 and 40 orbitals, but for one chunk of values."""
    m, _, _, wf, grid = h2co
    coefficients = np.asarray(m.results.wavefunction.MO_coefs[0], dtype=float)

    def peak(n):
        rows = coefficients[np.arange(n) % len(coefficients)]
        tracemalloc.start()
        try:
            wf.weighted_products(np.ones(n), rows, None, *grid)
            return tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
    few, many = peak(10), peak(40)
    chunk = qmckl_backend.POINT_CHUNK * 8
    # 30 more orbitals: their values on one chunk, and the copies of them (at most 4), not on the whole grid
    assert many - few < 4 * 30 * chunk, (few, many)
