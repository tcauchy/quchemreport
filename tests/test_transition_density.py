"""Transition densities and transition dipoles of the excited states (27/11/2026).

data_enrichment.transition_densities.ES_densities computes the transition density
rho_T = f sum_ia (X_ia + Y_ia) phi_i phi_a through the natural transition orbitals of X + Y
(data_enrichment.transition_densities.transition_orbital_pairs), and its dipole;
chiroptics.transition_dipole turns it into the charge density with the phase of the dipole of the
log and measures how far the printed amplitudes are from that dipole. The overlap density sum C^2
phi_i phi_a used before lost the signs of the amplitudes (3 to 53 degrees away from the dipole of
Gaussian on HCFClBr, studies/2026-11-27-calibrations/transition_dipole).

Data: gaussian/h2co (default printing: X above 0.1), gaussian/h2co/TD_full (IOp(9/40=4): all
the X and Y amplitudes), orca6/h2co. The de-excitations (Y) and the ORCA transition dipoles
are read by cclib with the patches of the cclib branches deexcitation-amplitudes and
transition-dipoles; without them the corresponding tests are skipped.

Run (see tests/README.md): tests/run_tests.sh -k transition_density
"""
from quchemreport.utility_services.settings import surface_colors
from quchemreport.utility_services.picture_manifest import PictureManifest
from quchemreport.utility_services.settings import DEFAULT_ISOVALUE_RULES
import numpy as np
import pytest

from quchemreport.utility_services import units
from tests.helpers import read_steps


# Default iso-value rules, no picture drawn: the captions give the rule only
NO_PICTURES = PictureManifest(DEFAULT_ISOVALUE_RULES)

def model(path, solver="gaussian"):
    return read_steps(path, solver)[-1]


def td_output(m, states, step=0.15):
    from quchemreport.data_enrichment import transition_densities
    es = m.results.excited_states
    transitions = [es.et_transitions[k] for k in states]
    deexcitations = [es.et_deexcitations[k] for k in states] if es.et_deexcitations else None
    out, X, Y, Z = transition_densities.ES_densities(m, transitions, grid_step=step, nproc=4, deexcitations=deexcitations)
    return out, transitions, X


def test_split_deexcitations():
    """cclib stores Y with the orbitals reversed (Q-Chem convention); they are kept apart."""
    from types import SimpleNamespace
    from quchemreport.parser_engine.scanlog import split_deexcitations
    es = SimpleNamespace(et_transitions=[[[(7, 0), (8, 0), 0.7], [(8, 0), (7, 0), -0.05], [(6, 1), (9, 1), 0.1]]],
                         et_deexcitations=None)
    split_deexcitations(es)
    assert es.et_transitions == [[((7, 0), (8, 0), 0.7), ((6, 1), (9, 1), 0.1)]]
    assert es.et_deexcitations == [[((7, 0), (8, 0), -0.05)]]


def test_lambda_pairs_keep_every_printed_pair():
    """Lambda uses k = X + Y on every printed pair (Peach 2008 eq. 3), X alone without de-excitations
    (TDA, default printing); the smallest k^2 beyond LAMBDA_WEIGHT_KEPT of their sum are left out."""
    from quchemreport.data_enrichment.transition_densities import lambda_pairs
    x = [((7, 0), (8, 0), 0.69), ((6, 0), (8, 0), 0.05), ((7, 0), (9, 0), -0.12), ((5, 0), (8, 0), float("nan"))]
    y = [((7, 0), (8, 0), -0.04), ((6, 0), (9, 0), 0.02)]
    assert lambda_pairs(x, []) == {((7, 0), (8, 0)): 0.69, ((7, 0), (9, 0)): -0.12, ((6, 0), (8, 0)): 0.05}
    assert lambda_pairs(x, y) == pytest.approx({((7, 0), (8, 0)): 0.65, ((7, 0), (9, 0)): -0.12,
                                                ((6, 0), (8, 0)): 0.05, ((6, 0), (9, 0)): 0.02})
    tiny = [((7, 0), (8, 0), 1.0), ((6, 0), (8, 0), 1e-3)]           # k^2 = 1e-6 of the sum: left out
    assert list(lambda_pairs(tiny, [])) == [((7, 0), (8, 0))]
    assert lambda_pairs([((7, 0), (8, 0), float("nan"))], []) == {}


def test_lambda_sums_over_every_printed_pair():
    """[science] 08/12/2026, Peach, Benfield, Helgaker, Tozer 2008, eq. 4: Lambda over all the pairs.
    H2CO S4 printed with every amplitude (IOp(9/40=4), X and Y, 56 pairs): 0.80052 from an
    independent implementation (studies/2026-11-28-review/point_formulas/lambda_nto.py,
    |phi| stored in float32, pairs with |k| >= 1e-3), on the same grid of 0.15 bohr; the former
    sum over the main pairs (3 pairs, |X| >= 0.1) gave 0.81218. A single pair gives O_ia itself."""
    from quchemreport.data_enrichment import orbitals_on_grid, qmckl_backend
    from quchemreport.data_enrichment.transition_densities import lambda_indices
    m = model("gaussian/h2co/TD_full.log")
    es = m.results.excited_states
    X, Y, Z = qmckl_backend.Wavefunction(m, nproc=4).grid(0.15)
    d3r = 0.15 ** 3
    value = lambda_indices(m, [es.et_transitions[3]], [es.et_deexcitations[3]], X, Y, Z, d3r, 4)[0]
    assert value == pytest.approx(0.80052, abs=2e-4)
    assert abs(value - 0.81218) > 0.01
    one = [((7, 0), (9, 0), 1.0)]
    grids, *_ = orbitals_on_grid.MOs_on_grid(m, [7, 9], spin="alpha", grid_step=0.15, nproc=4)
    direct = float(np.sum(np.abs(grids[0]) * np.abs(grids[1])) * d3r)
    assert lambda_indices(m, [one], [[]], X, Y, Z, d3r, 4)[0] == pytest.approx(direct, rel=1e-10)


def test_transition_pairs_give_the_sum_over_orbitals():
    """The natural transition orbital pairs give sum_ia c phi_i phi_a (all the pairs kept)."""
    from quchemreport.data_enrichment import orbitals_on_grid, transition_densities
    m = model("gaussian/h2co/TD.log")
    t = m.results.excited_states.et_transitions[3]      # several amplitudes
    rho = transition_densities.transition_density(m, t, [], orbitals_on_grid.MOs_on_grid(m, [0], grid_step=0.2)[1], 0.2, 4)
    mos = sorted({x for (i, _), (a, _), _ in t for x in (i, a)})
    grids, *_ = orbitals_on_grid.MOs_on_grid(m, mos, spin="alpha", grid_step=0.2, nproc=4)
    phi = dict(zip(mos, grids))
    direct = np.sqrt(2) * sum(c * phi[i] * phi[a] for (i, _), (a, _), c in t)
    assert np.max(np.abs(rho - direct)) < 1e-6 * np.max(np.abs(direct))


def test_default_printing_gives_the_direction_but_not_the_norm():
    """X above 0.1 only: the dipole of the density is not the dipole of the log (Y missing),
    the deviation says so; the arrow is the dipole of the log, with the phase of the density."""
    from quchemreport.data_enrichment import chiroptics
    m = model("gaussian/h2co/TD.log")
    es = m.results.excited_states
    states = [k for k, f in enumerate(es.et_oscs) if f > 0.01]
    out, transitions, _ = td_output(m, states)
    for j, k in enumerate(states):
        tdm = chiroptics.transition_dipole(out[j], es.et_eldips[k], es.et_sym[k], transitions[j])
        assert tdm["source"] == "log"
        assert np.allclose(tdm["dipole"], es.et_eldips[k])
        grid, log = np.array(tdm["grid"]), np.array(es.et_eldips[k])
        assert grid @ log > 0                                  # phase of the log
        assert tdm["deviation"] > 0.05                         # Y missing: approximate


def test_all_amplitudes_give_the_dipole_of_the_log():
    from quchemreport.data_enrichment import chiroptics
    m = model("gaussian/h2co/TD_full.log")
    es = m.results.excited_states
    if not any(es.et_deexcitations):
        pytest.skip("cclib without the de-excitation amplitudes (branch deexcitation-amplitudes)")
    states = list(range(len(es.et_oscs)))
    out, transitions, _ = td_output(m, states)
    for j, k in enumerate(states):
        tdm = chiroptics.transition_dipole(out[j], es.et_eldips[k], es.et_sym[k], transitions[j])
        if np.linalg.norm(es.et_eldips[k]) > 0.05:
            assert tdm["deviation"] < 0.05, (k, tdm["deviation"])
        else:
            assert tdm["dipole"] is None                       # forbidden: no arrow
            assert np.linalg.norm(tdm["grid"]) < 0.01


def test_restricted_triplets_have_no_charge_transition_density():
    from quchemreport.data_enrichment import chiroptics
    m = model("gaussian/h2co/TD_T.log")
    es = m.results.excited_states
    out, transitions, _ = td_output(m, [0])
    assert chiroptics.transition_dipole(out[0], es.et_eldips[0], es.et_sym[0], transitions[0]) is None


def test_orca_transition_dipoles():
    """ORCA (TDA by default, amplitudes with weights above 0.01): dipoles read by cclib; the
    bright single-configuration states are reproduced by the amplitudes (a weak one, S3 with
    |mu| = 0.085 e.bohr, depends on the amplitudes below the printing threshold: 0.49)."""
    from quchemreport.data_enrichment import chiroptics
    m = model("orca6/h2co/TD.out", "orca")
    es = m.results.excited_states
    if es.et_eldips is None:
        pytest.skip("cclib without the ORCA transition dipoles (branch transition-dipoles)")
    hartree = units.hartree_from_cm1_cclib(np.asarray(es.et_energies))
    assert np.allclose(2 / 3 * hartree * np.sum(np.asarray(es.et_eldips) ** 2, axis=1), es.et_oscs, atol=1e-4)
    single = [k for k, t in enumerate(es.et_transitions)
              if len(t) == 1 and np.linalg.norm(es.et_eldips[k]) > 0.3]
    assert single
    out, transitions, _ = td_output(m, single)
    for j, k in enumerate(single):
        tdm = chiroptics.transition_dipole(out[j], es.et_eldips[k], es.et_sym[k], transitions[j])
        assert tdm["deviation"] < 0.1, (k, tdm["deviation"])


def test_report_warning_and_caption():
    from quchemreport.report_generator import excited_states
    assert excited_states.transition_density_warning([]) is None
    text = excited_states.transition_density_warning(["S1 (1.4)", "S3 (0.9)"])
    assert "S1 (1.4), S3 (0.9)" in text and "IOp(9/40=4)" in text
    caption = excited_states.transition_density_caption(False, [], "TD.log", colors=surface_colors(), pictures=NO_PICTURES)
    assert r"\frac{2}{3}" in caption and "TD.log" in caption
    assert "emitting states" in excited_states.transition_density_caption(False, [], "OPT_ES1.log", emission=True, colors=surface_colors(), pictures=NO_PICTURES)


def test_exact_difference_density():
    """Attachment - detachment: the diagonal sum C^2 (phi_a^2 - phi_i^2) for one configuration,
    zero integral and a positive part of about one electron for several configurations."""
    from quchemreport.data_enrichment import orbitals_on_grid, transition_densities
    m = model("gaussian/h2co/TD.log")
    es = m.results.excited_states
    X = orbitals_on_grid.MOs_on_grid(m, [0], grid_step=0.2)[1]
    d3r = 0.2 ** 3
    single = next(t for t in es.et_transitions if len(t) == 1)
    (i, _), (a, _), c = single[0]
    grids, *_ = orbitals_on_grid.MOs_on_grid(m, [i, a], spin="alpha", grid_step=0.2, nproc=4)
    exact = transition_densities.difference_density(m, single, [], X, 0.2, 4)
    assert np.max(np.abs(exact - c * c * (grids[1] ** 2 - grids[0] ** 2))) < 1e-8 * np.max(np.abs(exact))
    several = max(es.et_transitions, key=len)
    rho = transition_densities.difference_density(m, several, [], X, 0.2, 4)
    assert abs(np.sum(rho) * d3r) < 0.02
    assert 0.3 < np.sum(rho[rho > 0]) * d3r < 1.0


def test_magnetic_dipole_for_chiral_molecules_only():
    """-m (Gaussian sign) is returned with the dipole of the log (chirality: tests/test_chirality.py)."""
    from quchemreport.data_enrichment import chiroptics
    assert chiroptics.largest_rotatory_strength(None) is None
    assert chiroptics.largest_rotatory_strength([0.0, -13.56]) == 13.56
    m = model("gaussian/h2co/TD.log")
    es = m.results.excited_states
    k = int(np.argmax(es.et_oscs))
    out, transitions, _ = td_output(m, [k])
    tdm = chiroptics.transition_dipole(out[0], es.et_eldips[k], es.et_sym[k], transitions[0], [0.1, -0.2, 0.3])
    assert tdm["magnetic"] == [-0.1, 0.2, -0.3]
    out, transitions, _ = td_output(m, [k])
    assert chiroptics.transition_dipole(out[0], es.et_eldips[k], es.et_sym[k], transitions[0])["magnetic"] is None


def test_phase_follows_the_dipole_of_the_log():
    """chiroptics.transition_dipole: the transition density is turned into the charge density
    -rho_T, then its phase is flipped when its dipole is opposite to the dipole printed in the log
    (synthetic entry, coverage of 06/12/2026, audit point E4, point 4: the flip was never run)."""
    import numpy as np
    from quchemreport.data_enrichment.chiroptics import transition_dipole
    from quchemreport.utility_services.computed_data import ExcitedStateDensities
    transitions = [((7, 0), (8, 0), 0.7)]
    rho = np.array([1.0, -2.0, 3.0])

    def entry():
        return ExcitedStateDensities(None, None, 0.0, 0.0, 0.0, None, None, rho.copy(), [1.0, 0.0, 0.0],
                                     [0.0, 0.0, 0.0])

    same = entry()
    out = transition_dipole(same, [0.9, 0.0, 0.0], "Singlet-A", transitions)
    assert np.allclose(same.transition_density, -rho) and out["grid"] == [1.0, 0.0, 0.0] and out["source"] == "log"
    opposite = entry()
    out = transition_dipole(opposite, [-0.9, 0.0, 0.0], "Singlet-A", transitions)
    assert np.allclose(opposite.transition_density, rho)                    # -rho_T, then flipped
    assert out["grid"] == [-1.0, 0.0, 0.0] and out["dipole"] == [-0.9, 0.0, 0.0]
    assert out["deviation"] == pytest.approx(0.1 / 0.9)
    forbidden = entry()                                     # dipole of the log ~ 0: no flip
    transition_dipole(forbidden, [0.0, 0.0, 0.0], "Singlet-A", transitions)
    assert np.allclose(forbidden.transition_density, -rho)


def test_zero_transition_density_is_centred_on_the_atoms():
    """O2, Gaussian 09, T3 (3Sigma_u+ from X3Sigma_g-): the transition density is zero by symmetry
    (|rho_T| <= 7e-17). Its |rho_T|-weighted centre was rounding noise, 0.156 bohr off the bond middle
    on the cluster, elsewhere on another machine (10/12/2026, PLAN_TDIP.md); D_inf_h puts any centre
    of the molecule at the inversion centre, the bond middle: (0, 0, 0) in the standard orientation
    printed by Gaussian (O at z = +/-0.601312 A). T1 (a real density) keeps its weighted centre."""
    from quchemreport.data_enrichment import isovalues
    m = model("gaussian/o2/TD.log")
    assert np.allclose(np.reshape(m.results.geometry.elements_3D_coords, (-1, 3)),
                       [[0, 0, 0.601312], [0, 0, -0.601312]])
    out, _, X = td_output(m, [0, 2])
    assert isovalues.zero_field(out[1].transition_density)
    assert np.allclose(out[1].centre, 0.0, rtol=0, atol=1e-12)
    assert not isovalues.zero_field(out[0].transition_density)
    assert abs(out[0].centre[2]) < 1e-6 and np.allclose(out[0].centre[:2], 0, atol=1e-3)


def test_density_centre():
    """Weighted mean of the points for a real density; centroid of the atoms for a zero one."""
    from quchemreport.data_enrichment.transition_densities import density_centre
    X, Y, Z = np.mgrid[-2:2:5j, -2:2:5j, -2:2:5j]
    atoms = np.array([[0.0, 0.0, 1.0], [0.0, 3.0, -1.0], [3.0, 0.0, 0.0]])
    rho = np.zeros(X.shape)
    rho[4, 2, 2], rho[0, 2, 2] = 3.0, -1.0           # |rho| 3 at x = 2, 1 at x = -2
    assert np.allclose(density_centre(rho, X, Y, Z, atoms), [1.0, 0.0, 0.0])
    assert np.allclose(density_centre(1e-17 * rho, X, Y, Z, atoms), [1.0, 1.0, 0.0])
    assert np.allclose(density_centre(np.zeros(X.shape), X, Y, Z, atoms.ravel()), [1.0, 1.0, 0.0])


def test_only_the_selected_states_are_computed():
    """[refactor] 14/12/2026, audit finding F-ENG-2: ES_densities computes the grids and Lambda of the
    states asked for only (indices, the selected states); the others give None, and the computed
    ones equal those of a run over every state (the values of a state do not depend on the others).
    H2CO printed with every amplitude (X and Y)."""
    from quchemreport.data_enrichment import transition_densities
    m = model("gaussian/h2co/TD_full.log")
    es = m.results.excited_states
    states = range(len(es.et_transitions))
    every, *_ = transition_densities.ES_densities(m, es.et_transitions, grid_step=0.2, nproc=4,
                                                  deexcitations=es.et_deexcitations)
    some, *_ = transition_densities.ES_densities(m, es.et_transitions, grid_step=0.2, nproc=4,
                                                 deexcitations=es.et_deexcitations, indices=[1, 3])
    assert len(some) == len(every) == len(states)
    assert [k for k in states if some[k] is not None] == [1, 3]
    for k in (1, 3):
        assert some[k].lambda_index == pytest.approx(every[k].lambda_index, rel=1e-10)
        np.testing.assert_allclose(some[k].edd, every[k].edd, rtol=0, atol=1e-12)
        np.testing.assert_allclose(some[k].transition_density, every[k].transition_density, rtol=0, atol=1e-12)
        assert some[k].d_ct_pm == pytest.approx(every[k].d_ct_pm, rel=1e-10)
        assert some[k].q_ct == pytest.approx(every[k].q_ct, rel=1e-10)
    none, *_ = transition_densities.ES_densities(m, es.et_transitions, grid_step=0.2, nproc=4,
                                                 deexcitations=es.et_deexcitations, indices=[])
    assert none == [None] * len(states)
