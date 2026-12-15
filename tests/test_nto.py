import unittest
import numpy as np

from quchemreport.data_enrichment.nto import build_nto_pairs


class NTOTests(unittest.TestCase):
    def test_two_independent_transitions_are_two_pairs(self):
        transitions = [((0, 0), (2, 0), .8), ((1, 0), (3, 0), .6)]
        pairs, norm = build_nto_pairs(transitions, [np.eye(4)], [1], min_weight=0)
        np.testing.assert_allclose([p.weight for p in pairs], [.64, .36])
        self.assertAlmostEqual(norm, 1)
        np.testing.assert_allclose(np.abs(pairs[0].hole), [1, 0, 0, 0])
        np.testing.assert_allclose(np.abs(pairs[0].electron), [0, 0, 1, 0])

    def test_shared_final_orbital_produces_one_pair(self):
        transitions = [((0, 0), (2, 0), .8), ((1, 0), (2, 0), -.6)]
        pairs, _ = build_nto_pairs(transitions, [np.eye(3)], [1], min_weight=0)
        self.assertEqual(len(pairs), 1)
        np.testing.assert_allclose(np.abs(pairs[0].hole), [.8, .6, 0])
        self.assertLess(pairs[0].hole[0] * pairs[0].hole[1], 0)

    def test_open_shell_weights_share_one_normalization(self):
        transitions = [((0, 0), (1, 0), .8), ((0, 1), (1, 1), .6)]
        pairs, _ = build_nto_pairs(transitions, [np.eye(2), np.eye(2)], [0, 0])
        self.assertEqual([p.spin for p in pairs], ["alpha", "beta"])
        np.testing.assert_allclose([p.weight for p in pairs], [.64, .36])

    def test_deexcitations_enter_the_matrix_and_the_completeness(self):
        """[science] 08/12/2026: NTO = SVD of X + Y (Plasser et al. 2014, eq. 53); since 10/12/2026 the
        completeness is sum X^2 - sum Y^2 (nto.amplitude_norm, point_completeness/PLAN.md): 1 - 0.04."""
        transitions = [((0, 0), (2, 0), .8), ((1, 0), (3, 0), .6)]
        deexcitations = [((1, 0), (3, 0), .2)]
        pairs, norm = build_nto_pairs(transitions, [np.eye(4)], [1], min_weight=0, deexcitations=deexcitations)
        np.testing.assert_allclose([p.weight for p in pairs], [.64 / 1.28, .64 / 1.28])
        self.assertAlmostEqual(norm, 0.96)
        pairs, _ = build_nto_pairs(transitions, [np.eye(4)], [1], min_weight=0)      # TDA: X alone
        np.testing.assert_allclose([p.weight for p in pairs], [.64, .36])

    def test_real_log_with_every_amplitude(self):
        """H2CO S4, Gaussian 09 IOp(9/40=4): first pair 0.6985 with X + Y (independent SVD,
        validation/revue_complete_20261128/point_formulas/lambda_nto.py), 0.7823 with X alone."""
        from tests.helpers import read_steps
        m = read_steps("gaussian/h2co/TD_full.log")[-1]
        es, wf = m.results.excited_states, m.results.wavefunction
        pairs, norm = build_nto_pairs(es.et_transitions[3], wf.MO_coefs, wf.homo_indexes, min_weight=0,
                                      deexcitations=es.et_deexcitations[3])
        self.assertAlmostEqual(pairs[0].weight, 0.69850, delta=1e-4)
        # complete set of a full TD-DFT state: sum X^2 - sum Y^2 = 1 (sum X^2 = 1.0155 alone, the value
        # of x_norm until 10/12/2026)
        self.assertAlmostEqual(norm, 1.0, delta=1e-4)
        pairs, _ = build_nto_pairs(es.et_transitions[3], wf.MO_coefs, wf.homo_indexes, min_weight=0)
        self.assertAlmostEqual(pairs[0].weight, 0.78233, delta=1e-4)

    def test_rejects_missing_or_incompatible_orbitals(self):
        with self.assertRaises(ValueError):
            build_nto_pairs([((0, 0), (3, 0), 1.)], [np.eye(2)], [0])
        with self.assertRaises(ValueError):
            build_nto_pairs([((0, 0), (1, 1), 1.)], [np.eye(2), np.eye(2)], [0, 0])


class SelectionTests(unittest.TestCase):
    @staticmethod
    def _data(energies, oscs, rots):
        from types import SimpleNamespace as NS
        es = NS(et_energies=[energies], et_oscs=[oscs], et_rot=[rots])
        # the selection reads the rotatory strengths of the spectrum (chiroptics.spectrum_rotatory_strengths,
        # F-SCI-3, 15/12/2026): here the same as et_rot (no velocity dipoles)
        derived = NS(excited_states=NS(spectrum_rotatory_strengths=[rots]))
        return NS(results=NS(excited_states=es), derived=derived)

    def test_dominant_only_without_rotatory_strengths(self):
        from quchemreport.data_enrichment.excited_states import select_excited_states_indices
        data = self._data([1.0] * 8, [0.0] * 5 + [0.5, 0.01, 0.2], None)
        self.assertEqual(select_excited_states_indices(data, 0, "dominant_only"), [0, 1, 2, 3, 4, 5, 7])

    def test_dominant_only_with_rotatory_strengths(self):
        from quchemreport.data_enrichment.excited_states import select_excited_states_indices
        data = self._data([1.0] * 7, [0.0] * 7, [0.0] * 5 + [50.0, 1.0])
        self.assertEqual(select_excited_states_indices(data, 0, "dominant_only"), [0, 1, 2, 3, 4, 5])


if __name__ == "__main__":
    unittest.main()
