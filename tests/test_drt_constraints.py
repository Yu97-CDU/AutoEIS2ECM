# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import unittest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

_MODULE_PATH = Path(__file__).resolve().parents[1] / 'pyDRTtools' / 'drt_constraints.py'
_SPEC = spec_from_file_location('drt_constraints_under_test', _MODULE_PATH)
_CONSTRAINTS = module_from_spec(_SPEC)
_SPEC.loader.exec_module(_CONSTRAINTS)

DRT_SIGN_CONVENTIONAL = _CONSTRAINTS.DRT_SIGN_CONVENTIONAL
DRT_SIGN_FREE = _CONSTRAINTS.DRT_SIGN_FREE
DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE = _CONSTRAINTS.DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE
build_drt_inequality_constraints = _CONSTRAINTS.build_drt_inequality_constraints
estimate_fourth_quadrant_boundary = _CONSTRAINTS.estimate_fourth_quadrant_boundary
is_auto_drt_boundary = _CONSTRAINTS.is_auto_drt_boundary


class DRTConstraintTests(unittest.TestCase):
    def setUp(self):
        self.tau = np.array([0.1, 1.0, 10.0])

    def test_conventional_mode_constrains_every_variable_nonnegative(self):
        G, h, meta = build_drt_inequality_constraints(
            2, self.tau, DRT_SIGN_CONVENTIONAL, negative_tau_start=1.0
        )
        np.testing.assert_allclose(G, -np.eye(5))
        np.testing.assert_allclose(h, np.zeros(5))
        self.assertEqual(meta['drt_nonnegative_count'], 3)
        self.assertEqual(meta['drt_signed_count'], 0)

    def test_fourth_quadrant_mode_strongly_partitions_coefficients(self):
        G, h, meta = build_drt_inequality_constraints(
            2,
            self.tau,
            DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
            negative_tau_start=1.0,
        )
        expected = np.zeros((5, 5))
        expected[0, 0] = -1.0
        expected[1, 1] = -1.0
        expected[2, 2] = -1.0  # tau=0.1 s remains non-negative
        expected[3, 3] = 1.0   # tau=1 s is constrained non-positive
        expected[4, 4] = 1.0   # tau=10 s is constrained non-positive
        np.testing.assert_allclose(G, expected)
        np.testing.assert_allclose(h, np.zeros(5))
        self.assertEqual(meta['drt_nonnegative_count'], 1)
        self.assertEqual(meta['drt_nonpositive_count'], 2)
        self.assertEqual(meta['drt_signed_count'], 0)

    def test_free_signed_mode_keeps_only_series_terms_nonnegative(self):
        G, _, meta = build_drt_inequality_constraints(
            2, self.tau, DRT_SIGN_FREE, negative_tau_start=1.0
        )
        expected = np.zeros((2, 5))
        expected[0, 0] = -1.0
        expected[1, 1] = -1.0
        np.testing.assert_allclose(G, expected)
        self.assertEqual(meta['drt_nonnegative_count'], 0)
        self.assertEqual(meta['drt_signed_count'], 3)

    def test_free_signed_imaginary_only_problem_can_have_no_inequalities(self):
        G, h, meta = build_drt_inequality_constraints(
            0, self.tau, DRT_SIGN_FREE, negative_tau_start=1.0
        )
        self.assertEqual(G.shape, (0, 3))
        self.assertEqual(h.shape, (0,))
        self.assertEqual(meta['series_nonnegative_count'], 0)

    def test_fourth_quadrant_mode_guards_reconstructed_gamma_only_at_low_frequency(self):
        gamma_tau = np.array([0.2, 2.0])
        gamma_mapping = np.array([
            [1.0, 0.2, 0.1],
            [0.1, 0.2, 1.0],
        ])
        G, _, meta = build_drt_inequality_constraints(
            1,
            self.tau,
            DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
            negative_tau_start=1.0,
            gamma_mapping=gamma_mapping,
            gamma_tau_vec=gamma_tau,
        )
        np.testing.assert_allclose(G[-1, 1:], gamma_mapping[1])
        self.assertEqual(meta['gamma_nonnegative_guard_count'], 0)
        self.assertEqual(meta['gamma_nonpositive_guard_count'], 1)

    def test_earlier_allowed_mode_identifier_upgrades_to_strong_constraint(self):
        _, _, meta = build_drt_inequality_constraints(
            0,
            self.tau,
            'low_frequency_negative_allowed',
            negative_tau_start=1.0,
        )
        self.assertEqual(meta['sign_mode'], DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE)
        self.assertEqual(meta['drt_nonpositive_count'], 2)

    def test_invalid_tau_start_is_rejected(self):
        with self.assertRaises(ValueError):
            build_drt_inequality_constraints(
                1,
                self.tau,
                DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
                negative_tau_start=0.0,
            )

    def test_auto_boundary_uses_terminal_low_frequency_crossing_only(self):
        # The high-frequency positive segment represents lead inductance and
        # must not be mistaken for the low-frequency fourth-quadrant branch.
        freq = np.array([1e4, 1e3, 10.0, 1.0, 0.1, 0.01])
        z_imag = np.array([0.10, 0.01, -0.20, -0.10, 0.02, 0.04])
        meta = estimate_fourth_quadrant_boundary(freq, z_imag)

        fraction = 0.10 / (0.02 + 0.10)
        expected_frequency = np.exp(
            np.log(1.0) + fraction * (np.log(0.1) - np.log(1.0))
        )
        self.assertAlmostEqual(meta['crossover_frequency_hz'], expected_frequency)
        self.assertAlmostEqual(
            meta['negative_tau_start'],
            1.0 / (2.0 * np.pi * expected_frequency),
        )
        self.assertEqual(meta['terminal_fourth_quadrant_point_count'], 2)

    def test_auto_boundary_is_order_independent(self):
        freq = np.array([0.01, 10.0, 0.1, 1.0])
        z_imag = np.array([0.04, -0.20, 0.02, -0.10])
        shuffled = estimate_fourth_quadrant_boundary(freq, z_imag)
        ordered = estimate_fourth_quadrant_boundary(freq[::-1], z_imag[::-1])
        self.assertAlmostEqual(
            shuffled['negative_tau_start'], ordered['negative_tau_start']
        )

    def test_auto_boundary_rejects_single_noisy_low_frequency_point(self):
        with self.assertRaisesRegex(ValueError, 'at least 2 consecutive'):
            estimate_fourth_quadrant_boundary(
                np.array([10.0, 1.0, 0.1]),
                np.array([-0.2, -0.1, 1e-3]),
            )

    def test_auto_boundary_rejects_spectrum_without_low_frequency_fourth_quadrant(self):
        with self.assertRaisesRegex(ValueError, 'fourth-quadrant boundary'):
            estimate_fourth_quadrant_boundary(
                np.array([10.0, 1.0, 0.1]),
                np.array([-0.2, -0.1, -0.01]),
            )

    def test_auto_boundary_aliases(self):
        self.assertTrue(is_auto_drt_boundary(None))
        self.assertTrue(is_auto_drt_boundary('Auto'))
        self.assertTrue(is_auto_drt_boundary(''))
        self.assertFalse(is_auto_drt_boundary(1.0))


if __name__ == '__main__':
    unittest.main()
