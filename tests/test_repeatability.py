# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import os
import tempfile
import unittest
import zipfile

import numpy as np

from pyDRTtools.repeatability_analysis import (
    create_repeatability_zip,
    default_parameter_settings,
    export_repeatability_results,
    format_mean_pm_sd,
    normalize_branch_order,
    run_repeatability,
    summarize_runs,
)
from pyDRTtools.repeatability_gui import _display_exponent, _format_value_axis
from pyDRTtools.ecm_model import calculate_drt_shape_metrics, build_ecm_drt_decomposition


BASE = {
    'R_ohm': 0.05, 'L': 1e-6, 'num_cap': 2, 'num_ind': 0,
    'R_cap1': 0.20, 'tau_cap1': 0.01, 'n_cap1': 0.80,
    'R_cap2': 0.40, 'tau_cap2': 1.00, 'n_cap2': 0.70,
}


def fake_fit(params, freqs, z_exp, induct_used, fit_method, constraint_mode, **kwargs):
    fit_params = dict(kwargs.get('initial_params') or params)
    fit_params.update({'num_cap': 2, 'num_ind': 0})
    return {
        'fit_params': fit_params,
        'error_metrics': {'rmse': 0.01, 'wrmse': 0.02},
        'optimizer_success': True,
        'optimizer_message': 'ok',
    }


class RepeatabilityTests(unittest.TestCase):
    def test_default_perturbations_are_drt_centered_standard_ranges(self):
        settings = {item['key']: item for item in default_parameter_settings(BASE, True)}
        self.assertEqual(settings['R_cap1']['magnitude'], 0.10)
        self.assertEqual(settings['tau_cap1']['magnitude'], 0.10)
        self.assertEqual(settings['n_cap1']['magnitude'], 0.02)

    def test_initialization_mode_keeps_priors_fixed_and_matched_baseline_uses_same_p0(self):
        calls = []

        def recording_fit(params, freqs, z_exp, induct_used, fit_method, constraint_mode, **kwargs):
            calls.append((dict(params), dict(kwargs['initial_params']), constraint_mode))
            return fake_fit(params, freqs, z_exp, induct_used, fit_method, constraint_mode, **kwargs)

        settings = default_parameter_settings(BASE, True)
        config = {
            'fit_method': 'Fast CNLS', 'constraint_mode': 'DRT n/tau constrained',
            'n_window': 0.08, 'n_prior_weight': 0.05,
            'tau_window_decades': 0.5, 'tau_prior_weight': 0.01,
            'r_prior_weight': 0.02, 'reference_params': BASE,
        }
        result = run_repeatability(
            BASE, settings, np.array([1.0, 10.0]), np.array([1+1j, 2+2j]), 1, config,
            repeat_count=2, random_seed=9, fit_callable=recording_fit,
            test_mode='Initialization Robustness', compare_eis_only=True,
        )
        self.assertEqual(len(calls), 4)
        for pair_index in range(2):
            selected, baseline = calls[2 * pair_index], calls[2 * pair_index + 1]
            self.assertEqual(selected[0], BASE)
            self.assertEqual(baseline[0], BASE)
            self.assertEqual(selected[1], baseline[1])
            self.assertEqual(baseline[2], 'EIS Only (Legacy)')
        self.assertTrue(result['compare_eis_only'])

    def test_drt_prior_mode_moves_prior_centers_with_sampled_values(self):
        calls = []

        def recording_fit(params, freqs, z_exp, induct_used, fit_method, constraint_mode, **kwargs):
            calls.append((dict(params), dict(kwargs['initial_params'])))
            return fake_fit(params, freqs, z_exp, induct_used, fit_method, constraint_mode, **kwargs)

        config = {
            'fit_method': 'Fast CNLS', 'constraint_mode': 'DRT n/tau constrained',
            'n_window': 0.08, 'n_prior_weight': 0.05,
            'tau_window_decades': 0.5, 'tau_prior_weight': 0.01,
            'r_prior_weight': 0.02, 'reference_params': BASE,
        }
        run_repeatability(
            BASE, default_parameter_settings(BASE, True), np.array([1.0, 10.0]),
            np.array([1+1j, 2+2j]), 1, config, repeat_count=2, random_seed=4,
            fit_callable=recording_fit, test_mode='DRT Prior Robustness',
        )
        self.assertTrue(all(prior == initial for prior, initial in calls))

    def test_drt_shape_error_is_zero_for_identical_reconstruction(self):
        tau = np.logspace(-4, 2, 180)
        _, gamma = build_ecm_drt_decomposition(tau, BASE)
        metrics = calculate_drt_shape_metrics(tau, gamma, BASE)
        self.assertAlmostEqual(metrics['normalized_shape_error'], 0.0, places=12)
        shifted = dict(BASE)
        shifted['tau_cap1'] *= 3.0
        shifted_metrics = calculate_drt_shape_metrics(tau, gamma, shifted)
        self.assertGreater(shifted_metrics['normalized_shape_error'], 0.0)

    def test_summary_reports_mean_plus_sd_and_units(self):
        runs = [
            {'success': True, 'fit_params': {'R_cap1': value}}
            for value in (0.20, 0.22, 0.24)
        ]
        item = summarize_runs(runs, ['R_cap1'])[0]
        self.assertEqual(item['delta_sd'], item['std'])
        self.assertEqual(item['unit'], 'Ohm.cm2')
        self.assertEqual(item['mean_pm_sd'], format_mean_pm_sd(item['mean'], item['std']))

    def test_plot_scale_uses_explicit_shared_magnitude_without_offset(self):
        from matplotlib.figure import Figure

        values = np.array([1.02e-6, 1.08e-6, 1.11e-6])
        self.assertEqual(_display_exponent(values), -6)
        axis = Figure().add_subplot(111)
        exponent = _format_value_axis(axis, 'x', 'L', values)
        self.assertEqual(exponent, -6)
        self.assertIn('10^{-6}', axis.get_xlabel())
        self.assertFalse(axis.xaxis.get_offset_text().get_visible())

    def test_sampling_is_reproducible_and_summarized(self):
        settings = default_parameter_settings(BASE, True)
        config = {
            'fit_method': 'Fast CNLS', 'constraint_mode': 'EIS Only (Legacy)',
            'n_window': 0.08, 'n_prior_weight': 0.05,
            'tau_window_decades': 0.5, 'tau_prior_weight': 0.01,
            'r_prior_weight': 0.02, 'reference_params': BASE,
        }
        args = (BASE, settings, np.array([1.0, 10.0]), np.array([1+1j, 2+2j]), 1, config)
        first = run_repeatability(*args, repeat_count=6, random_seed=7, fit_callable=fake_fit)
        second = run_repeatability(*args, repeat_count=6, random_seed=7, fit_callable=fake_fit)
        self.assertEqual(first['successful_runs'], 6)
        self.assertEqual(first['runs'][0]['initial_params'], second['runs'][0]['initial_params'])
        self.assertTrue(any(item['parameter'] == 'tau_cap1' for item in first['summary']))

    def test_branch_order_is_normalized_by_tau(self):
        swapped = dict(BASE)
        swapped.update({'tau_cap1': 5.0, 'tau_cap2': 0.1, 'R_cap1': 5.0, 'R_cap2': 1.0})
        normalized = normalize_branch_order(swapped)
        self.assertEqual(normalized['tau_cap1'], 0.1)
        self.assertEqual(normalized['R_cap1'], 1.0)

    def test_export_merges_summary_information_into_one_report(self):
        settings = default_parameter_settings(BASE, True)
        result = {
            'runs': [], 'summary': [], 'parameter_settings': settings,
        }
        with tempfile.TemporaryDirectory() as directory:
            paths = export_repeatability_results(result, directory)
            self.assertEqual(set(paths), {'raw', 'report'})
            self.assertTrue(all(os.path.isfile(path) for path in paths.values()))
            with open(paths['report'], encoding='utf-8-sig') as handle:
                report = handle.read()
            self.assertIn('### TEST METADATA ###', report)
            self.assertIn('### INITIAL PARAMETER SETTINGS ###', report)
            self.assertIn('### SELECTED METHOD PARAMETER SUMMARY ###', report)
            self.assertIn('### FAILED RUNS ###', report)

    def test_matched_baseline_adds_only_one_raw_csv_and_uses_combined_report(self):
        settings = default_parameter_settings(BASE, True)
        result = {
            'runs': [], 'summary': [], 'parameter_settings': settings,
            'baseline_runs': [
                {
                    'run': 1, 'success': False, 'elapsed_s': 0.1,
                    'error': 'baseline failed', 'fit_params': {},
                }
            ],
            'baseline_summary': [{'parameter': 'R_cap1', 'mean': 0.2}],
        }
        with tempfile.TemporaryDirectory() as directory:
            paths = export_repeatability_results(result, directory)
            self.assertEqual(set(paths), {'raw', 'report', 'eis_only_raw'})
            with open(paths['report'], encoding='utf-8-sig') as handle:
                report = handle.read()
            self.assertIn('### EIS ONLY PARAMETER SUMMARY ###', report)
            self.assertIn('baseline failed', report)

    def test_zip_package_contains_exports_and_readme_without_absolute_paths(self):
        settings = default_parameter_settings(BASE, True)
        result = {
            'runs': [], 'summary': [], 'parameter_settings': settings,
            'test_mode': 'Initialization Robustness', 'random_seed': 42,
            'requested_runs': 30, 'completed_runs': 30,
            'successful_runs': 30, 'failed_runs': 0,
        }
        with tempfile.TemporaryDirectory() as directory:
            export_dir = os.path.join(directory, 'generated')
            paths = export_repeatability_results(result, export_dir)
            zip_path = create_repeatability_zip(
                paths, os.path.join(directory, 'LR3RQ_repeatability_results'),
                result=result, data_filename='LR3RQ.csv',
            )
            self.assertTrue(zip_path.endswith('.zip'))
            self.assertTrue(os.path.isfile(zip_path))
            with zipfile.ZipFile(zip_path) as archive:
                names = archive.namelist()
                self.assertIn('README.txt', names)
                self.assertEqual(
                    set(names) - {'README.txt'},
                    {os.path.basename(path) for path in paths.values()},
                )
                self.assertTrue(all(not os.path.isabs(name) for name in names))
                readme = archive.read('README.txt').decode('utf-8')
                self.assertIn('Data file: LR3RQ.csv', readme)
                self.assertIn('Random seed: 42', readme)


if __name__ == '__main__':
    unittest.main()
