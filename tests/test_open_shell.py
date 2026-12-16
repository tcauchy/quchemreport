"""Open-shell molecules and report layout details found on O2 and HCFClBr (26/11/2026).

Logs: tests/data/gaussian/o2/TD.log (triplet O2, UKS TD-DFT, PBE0/6-31G(d)) and
tests/data/orca6/o2/OPT_ES1.out (triplet O2, ORCA 6.1, optimized excited state).
"""
import numpy as np
import pytest

from quchemreport.data_enrichment import spectra
from quchemreport.data_enrichment.wavefunction import degenerate_partners, show_degenerate_pairs
from quchemreport.report_generator.excited_states import fmt_spatial_symmetry
from quchemreport.report_generator.reactivity import fukui_table_atoms
from quchemreport.utility_services.naming import state_labels
from quchemreport.visualization_engine.spectrum_plots import spread_labels
from tests.helpers import read_steps


@pytest.mark.parametrize("path, solver", [("gaussian/o2/TD.log", "gaussian"), ("orca6/o2/OPT_ES1.out", "orca")])
def test_states_of_a_triplet_reference(path, solver):
    """cclib gives '3.002-?Sym' (Gaussian) or '???' (ORCA): the states are named after the
    multiplicity of the reference (T1, T2...) and their <S^2> is read in the log."""
    es = read_steps(path, solver)[-1].results.excited_states
    assert state_labels(es.et_sym)[:3] == ["T1", "T2", "T3"]
    assert len(es.et_s2) == len(es.et_energies)
    assert all(1.99 < s2 < 2.1 for s2 in es.et_s2[:8])
    if solver == "orca":
        # states 9-10 of the ORCA optimized state: 3.47, strongly contaminated (shown in bold)
        assert es.et_s2[8] > 3.4


def test_spatial_symmetry_of_linear_molecules():
    assert fmt_spatial_symmetry("sigma.u") == r"$\Sigma_{u}$"
    assert fmt_spatial_symmetry("B2") == "B2"


def test_fukui_table_lists_every_atom_of_small_or_symmetric_molecules():
    # O2: equal atoms, formerly an empty table (outliers only)
    assert fukui_table_atoms(2, [0.5, 0.5], [0.5, 0.5], [0.0, 0.0]) == ([0, 1], True)
    big = [0.0] * 30
    big[7] = 0.5
    atoms, all_atoms = fukui_table_atoms(30, big, [0.0] * 30, big)
    assert atoms == [7] and not all_atoms


def test_spectrum_grid_covers_every_band():
    """O2: the absorption curve stopped at 100000 cm-1, its bands at 125000 cm-1 were left out."""
    start, end, n = spectra.spectrum_grid([49534, 124733], 3000, None)
    assert start <= 49534 - 9000 and end >= 124733 + 9000
    assert np.isclose((end - start) / (n - 1), spectra.SPECTRUM_STEP)
    start, end, _ = spectra.spectrum_grid([49534], 3000, (10000, 30000))
    assert start <= 10000 and end >= 49534 + 9000


def test_spread_labels():
    # S1/S2 of HCFClBr at 6.28/6.38 eV: moved apart around their middle; S0 does not move
    out = spread_labels([6.28, 6.38, 0.0], 0.25)
    assert out[2] == 0.0
    assert np.isclose(out[1] - out[0], 0.25) and np.isclose(out[0] + out[1], 6.28 + 6.38)


def test_degenerate_pi_pair_seen_alike():
    """px and py seen along y: py points at the camera; both become combinations at 45 degrees."""
    g = np.linspace(-4, 4, 33)
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    envelope = np.exp(-(X ** 2 + Y ** 2 + Z ** 2) / 2)
    voxels = np.array([X * envelope, Y * envelope])
    energies = [-8.68, -8.68, 6.23]
    assert degenerate_partners(energies, 0) == [1]
    rotated = show_degenerate_pairs(voxels, [0, 1], energies, X, Y, Z, (0, 1, 0), (0, 0, 0), None)
    assert rotated == [(0, 1)]
    depth2 = Y ** 2
    q = [np.sum(v ** 2 * depth2) for v in voxels]
    assert np.isclose(q[0], q[1], rtol=1e-6)
    assert np.isclose(abs(np.sum(voxels[0] * X * envelope)) / np.sum((X * envelope) ** 2), np.sqrt(0.5), rtol=1e-6)


def test_degenerate_partner_computed_when_not_requested():
    g = np.linspace(-4, 4, 21)
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    envelope = np.exp(-(X ** 2 + Y ** 2 + Z ** 2) / 2)
    voxels = np.array([X * envelope])
    asked = []
    show_degenerate_pairs(voxels, [3], [0, 1, 2, -5.0, -5.0], X, Y, Z, (0, 1, 0), (0, 0, 0),
                          lambda k: asked.append(k) or Y * envelope)
    assert asked == [4]
    assert np.isclose(np.sum(voxels[0] ** 2 * Y ** 2), np.sum(voxels[0] ** 2 * X ** 2), rtol=1e-6)


def test_mep_ring_of_a_linear_molecule():
    """O2: the positive belt is one ring, formerly two arbitrary points on the hidden side."""
    from quchemreport.data_enrichment.mep_surface import merge_rings
    coords = [[0, 0, 1.136], [0, 0, -1.136]]
    belt = [{"kind": "max", "value": 0.0091, "position": [-1.85, -2.6, 0.0], "atom": 0, "distance": 3.4,
             "direction": [0, 0, 1]},
            {"kind": "max", "value": 0.0091, "position": [-2.6, -1.85, 0.0], "atom": 0, "distance": 3.4,
             "direction": [0, 0, 1]},
            {"kind": "min", "value": -0.0046, "position": [0, 0, 3.0], "atom": 0, "distance": 1.9,
             "direction": [0, 0, 1]}]
    merged = merge_rings(belt, coords, up=(0, 1, 0))
    rings = [e for e in merged if e.get("ring")]
    assert len(merged) == 2 and len(rings) == 1
    assert np.allclose(rings[0]["position"], [0, np.hypot(1.85, 2.6), 0])
    assert rings[0]["atoms"] == [0, 1] and rings[0]["atom"] == 0      # at the waist: both O (known error 1.15)
    # not linear: unchanged
    assert merge_rings(belt, coords + [[1, 0, 0]], up=(0, 1, 0)) == belt


def _plane_mesh(n=81, half=5.0):
    """Vertices and triangles of a square grid of the plane z = 0 (bohr)."""
    g = np.linspace(-half, half, n)
    X, Y = np.meshgrid(g, g, indexing="ij")
    points = np.column_stack([X.ravel(), Y.ravel(), np.zeros(X.size)])
    k = np.arange(n * n).reshape(n, n)
    a, b, c, d = k[:-1, :-1].ravel(), k[1:, :-1].ravel(), k[:-1, 1:].ravel(), k[1:, 1:].ravel()
    triangles = np.concatenate([np.column_stack([a, b, d]), np.column_stack([a, d, c])])
    return points, triangles, X, Y


def test_topological_prominence_filters_ripples_not_weak_sites():
    """Topological prominence (depth of the saddle towards a stronger extremum): a weak but
    isolated maximum (sigma-hole near 0) stands out; a bump of a few 1e-5 a.u. on the flank of a
    stronger maximum does not; minima behave as maxima of -V."""
    from quchemreport.data_enrichment.mep_surface import mesh_neighbours, group_prominences, PROMINENCE_MIN
    points, triangles, X, Y = _plane_mesh()
    nb = mesh_neighbours(len(points), triangles)
    centre = int(np.argmin(X.ravel() ** 2 + Y.ravel() ** 2))
    weak_site = (0.002 * np.exp(-(X ** 2 + Y ** 2)) - 0.006 * (1 - np.exp(-(X ** 2 + Y ** 2)))).ravel()
    p_site = group_prominences(weak_site, nb, "max", {centre: 0})[centre]
    assert p_site > PROMINENCE_MIN
    assert np.isclose(group_prominences(-weak_site, nb, "min", {centre: 0})[centre], p_site)
    # strong maximum at x = -3, ripple at the centre on its flank
    flank = (0.02 * np.exp(-((X + 3) ** 2 + Y ** 2) / 8) + 3e-5 * np.exp(-4 * (X ** 2 + Y ** 2))).ravel()
    top = int(np.argmax(flank))
    p = group_prominences(flank, nb, "max", {top: 0, centre: 1})
    assert p[top] > PROMINENCE_MIN > p[centre]


def test_equivalent_extrema_share_the_prominence_of_their_group():
    """Two equal maxima joined by a shallow saddle (the H atoms of a methyl group): apart, the
    weaker one is ended by the saddle; grouped, both keep the prominence of the group."""
    from quchemreport.data_enrichment.mep_surface import mesh_neighbours, group_prominences, PROMINENCE_MIN
    points, triangles, X, Y = _plane_mesh()
    # saddle about 0.2 kcal/mol below the two maxima
    V = 0.03 * (np.exp(-((X - 0.75) ** 2 + Y ** 2)) + np.exp(-((X + 0.75) ** 2 + Y ** 2))).ravel()
    nb = mesh_neighbours(len(points), triangles)
    left = int(np.argmax(np.where(points[:, 0] < 0, V, -1)))
    right = int(np.argmax(np.where(points[:, 0] > 0, V, -1)))
    apart = group_prominences(V, nb, "max", {left: 0, right: 1})
    together = group_prominences(V, nb, "max", {left: 0, right: 0})
    assert min(apart.values()) < PROMINENCE_MIN
    assert together[left] == together[right] == max(apart.values()) > PROMINENCE_MIN


def test_symmetry_classes_and_group_numbers():
    """Water: the two H atoms in the same class; numbering: members of a group share a number."""
    from quchemreport.data_enrichment.mep_surface import number_groups
    from quchemreport.utility_services.molecule_graph import symmetry_classes
    water = np.array([[0, 0, 0.2217], [0, 1.4309, -0.8867], [0, -1.4309, -0.8867]]) / 0.52917721092
    classes = symmetry_classes([8, 1, 1], water)
    assert classes[1] == classes[2] != classes[0]
    assert symmetry_classes(None, water) == [0, 1, 2]
    numbered = number_groups([{"_group": 7}, {"_group": 7}, {"_group": 3}])
    assert [e["group"] for e in numbered] == [1, 1, 2]
    assert [e["multiplicity"] for e in numbered] == [2, 2, 1]


def test_degenerate_groups_of_the_requested_orbitals():
    """data_enrichment.wavefunction.degenerate_groups (stored in ComputedData since 10/12/2026, audit
    point E1; the report only names them): per spin, each group once, in the order of the requested
    orbitals; a requested orbital without partner gives no group; None without energies or orbitals."""
    from quchemreport.data_enrichment.wavefunction import degenerate_groups
    alpha = [-20.0, -8.68, -8.68, 6.23, 6.23, 9.0]
    beta = [-20.0, -7.0, 1.5, 1.5, 9.0]
    assert degenerate_groups([alpha, beta], [[2, 1, 3, 5], [1, 3, 2]]) == [[[1, 2], [3, 4]], [[2, 3]]]
    assert degenerate_groups(None, [[1]]) is None and degenerate_groups([alpha], None) is None


def test_o2_report_names_the_degenerate_pi_orbitals():
    """O2, Gaussian 09 (triplet): the requested HOMO and HOMO-1 of each spin are halves of degenerate
    pi pairs; the groups are stored by compute_all_MO_labels_and_indexes and named by the report."""
    from quchemreport.data_enrichment.wavefunction import degenerate_groups
    m = read_steps("gaussian/o2/TD.log")[-1]
    energies = m.results.wavefunction.MO_energies
    homo = m.results.wavefunction.homo_indexes
    groups = degenerate_groups(energies, [[homo[0] - 1, homo[0]], [homo[1] - 1, homo[1]]])
    assert len(groups) == 2 and all(groups)
    for spin, spin_groups in enumerate(groups):
        for group in spin_groups:
            assert len(group) >= 2 and np.ptp([energies[spin][k] for k in group]) < 0.01
