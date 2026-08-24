# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

"""Repeatability analysis for DRT-initialized ECM fitting.

The module is deliberately GUI-independent so the stochastic sampling,
statistics, and CSV export can be unit-tested and reused by batch workflows.
"""

from __future__ import annotations

import copy
import csv
import os
import tempfile
import time
import zipfile

import numpy as np

from .ecm_fitting import fit_ecm_from_drt_priors
from .ecm_model import calculate_drt_shape_metrics


def parameter_keys(params, induct_used=True):
    keys = ['R_ohm']
    if induct_used:
        keys.append('L')
    for kind in ('cap', 'ind'):
        for index in range(1, int(params.get(f'num_{kind}', 0)) + 1):
            keys.extend([f'R_{kind}{index}', f'tau_{kind}{index}', f'n_{kind}{index}'])
    return keys


def default_parameter_settings(params, induct_used=True):
    """Return editable perturbation settings derived from current DRT priors."""
    settings = []
    for key in parameter_keys(params, induct_used):
        value = float(np.atleast_1d(params[key])[0])
        if key.startswith('tau_'):
            distribution, magnitude, lower, upper = 'Log-uniform', 0.10, max(value * 1e-3, 1e-12), value * 1e3
        elif key.startswith('n_'):
            distribution, magnitude = 'Uniform', 0.02
            lower = 0.55 if '_ind' in key else 0.30
            upper = 0.995
        elif key == 'L':
            distribution, magnitude, lower, upper = 'Log-uniform', 0.10, 0.0, max(abs(value) * 10.0, 1e-6)
        elif key.startswith('R_ind'):
            distribution, magnitude, lower, upper = 'Uniform', 0.10, value * 5.0, value * 0.05
        else:
            distribution, magnitude, lower, upper = 'Uniform', 0.10, 0.0, max(abs(value) * 5.0, 1e-6)
        settings.append({
            'key': key,
            'base_value': value,
            'distribution': distribution,
            'magnitude': magnitude,
            'lower': min(lower, upper),
            'upper': max(lower, upper),
            'enabled': key not in ('R_ohm', 'L'),
        })
    return settings


def _sample_value(setting, rng):
    base = float(setting['base_value'])
    if not setting.get('enabled', True) or setting.get('distribution') == 'Fixed':
        return base
    magnitude = max(0.0, float(setting.get('magnitude', 0.0)))
    lower = float(setting.get('lower', -np.inf))
    upper = float(setting.get('upper', np.inf))
    distribution = setting.get('distribution', 'Uniform')
    if distribution == 'Normal':
        scale = magnitude if setting['key'].startswith('n_') else abs(base) * magnitude
        sampled = rng.normal(base, max(scale, np.finfo(float).eps))
    elif distribution == 'Log-uniform':
        if base == 0:
            sampled = 0.0
        else:
            sign = -1.0 if base < 0 else 1.0
            sampled = sign * abs(base) * (10.0 ** rng.uniform(-magnitude, magnitude))
    else:
        span = magnitude if setting['key'].startswith('n_') else abs(base) * magnitude
        sampled = rng.uniform(base - span, base + span)
    return float(np.clip(sampled, lower, upper))


def sample_initial_parameters(base_params, settings, rng):
    sampled = copy.deepcopy(base_params)
    for setting in settings:
        sampled[setting['key']] = _sample_value(setting, rng)
    return sampled


def normalize_branch_order(params):
    """Sort like-signed branches by tau so run columns remain comparable."""
    normalized = copy.deepcopy(params)
    for kind in ('cap', 'ind'):
        count = int(normalized.get(f'num_{kind}', 0))
        records = []
        for index in range(1, count + 1):
            records.append(tuple(normalized[f'{name}_{kind}{index}'] for name in ('R', 'tau', 'n')))
        records.sort(key=lambda item: item[1])
        for index, (r_value, tau_value, n_value) in enumerate(records, 1):
            normalized[f'R_{kind}{index}'] = r_value
            normalized[f'tau_{kind}{index}'] = tau_value
            normalized[f'n_{kind}{index}'] = n_value
    return normalized


def _stability_label(key, mean, std, cv, q05, q95):
    if key.startswith('R_ind') or abs(mean) <= np.finfo(float).eps:
        relative_width = abs(q95 - q05) / max(abs(mean), np.finfo(float).eps)
        return 'Stable' if relative_width < 0.20 else ('Moderate' if relative_width < 0.40 else 'Unstable')
    if cv < 10.0:
        return 'Stable'
    if cv < 20.0:
        return 'Moderate'
    return 'Unstable'


def parameter_unit(key):
    if key == 'L':
        return 'H.cm2'
    if key == 'R_ohm' or key.startswith('R_'):
        return 'Ohm.cm2'
    if key.startswith('tau_'):
        return 's'
    return 'dimensionless'


def format_mean_pm_sd(mean, std):
    return f'{float(mean):.6g} ± {float(std):.3g}'


def summarize_runs(runs, parameter_names, reference_params=None):
    successful = [run for run in runs if run.get('success')]
    summary = []
    for key in parameter_names:
        values = np.asarray([run['fit_params'].get(key, np.nan) for run in successful], dtype=float)
        values = values[np.isfinite(values)]
        if values.size == 0:
            continue
        mean = float(np.mean(values))
        std = float(np.std(values, ddof=1)) if values.size > 1 else 0.0
        cv = float(abs(std / mean) * 100.0) if abs(mean) > np.finfo(float).eps else np.nan
        q05, q25, median, q75, q95 = np.percentile(values, [5, 25, 50, 75, 95])
        reference = float(reference_params.get(key, np.nan)) if reference_params else np.nan
        rel_bias = (median - reference) / abs(reference) * 100.0 if np.isfinite(reference) and abs(reference) > np.finfo(float).eps else np.nan
        summary.append({
            'parameter': key, 'count': int(values.size), 'mean': mean, 'median': float(median),
            'std': std, 'delta_sd': std, 'mean_pm_sd': format_mean_pm_sd(mean, std),
            'unit': parameter_unit(key),
            'cv_percent': cv, 'min': float(np.min(values)), 'max': float(np.max(values)),
            'q05': float(q05), 'q25': float(q25), 'q75': float(q75), 'q95': float(q95),
            'reference': reference, 'median_bias_percent': float(rel_bias),
            'stability': _stability_label(key, mean, std, cv, q05, q95),
        })
    return summary


def run_repeatability(
    base_params, parameter_settings, freqs, z_exp, induct_used, fit_config,
    repeat_count=200, random_seed=42, retries=0, progress_callback=None,
    cancel_callback=None, fit_callable=fit_ecm_from_drt_priors,
    test_mode='Initialization Robustness', compare_eis_only=False,
):
    rng = np.random.default_rng(int(random_seed))
    runs = []
    baseline_runs = []
    parameter_names = parameter_keys(base_params, bool(induct_used))
    for run_index in range(int(repeat_count)):
        if cancel_callback and cancel_callback():
            break
        initial = sample_initial_parameters(base_params, parameter_settings, rng)
        if test_mode == 'DRT Prior Robustness':
            prior_params = initial
        else:
            prior_params = base_params
        started = time.perf_counter()
        last_error = ''
        result = None
        for attempt in range(int(retries) + 1):
            try:
                result = fit_callable(
                    prior_params, freqs, z_exp, induct_used,
                    fit_config['fit_method'], fit_config['constraint_mode'],
                    n_window=fit_config['n_window'], n_prior_weight=fit_config['n_prior_weight'],
                    tau_window_decades=fit_config['tau_window_decades'],
                    tau_prior_weight=fit_config['tau_prior_weight'],
                    r_prior_weight=fit_config['r_prior_weight'],
                    downsample_target=fit_config.get('downsample_target', 0),
                    initial_params=initial,
                    optimizer_seed=int(random_seed) + run_index + attempt,
                )
                break
            except Exception as exc:  # retain failure and continue the batch
                last_error = str(exc)
        elapsed = time.perf_counter() - started
        if result is None:
            runs.append({'run': run_index + 1, 'success': False, 'error': last_error, 'elapsed_s': elapsed, 'initial_params': initial})
        else:
            fit_params = normalize_branch_order(result['fit_params'])
            metrics = result.get('error_metrics', {})
            shape_metrics = None
            if fit_config.get('drt_tau') is not None and fit_config.get('drt_gamma') is not None:
                try:
                    shape_metrics = calculate_drt_shape_metrics(
                        fit_config['drt_tau'], fit_config['drt_gamma'], fit_params
                    )
                except (ValueError, FloatingPointError):
                    shape_metrics = None
            runs.append({
                'run': run_index + 1, 'success': True, 'error': '', 'elapsed_s': elapsed,
                'initial_params': initial, 'fit_params': fit_params,
                'rmse': float(metrics.get('rmse', np.nan)),
                'wrmse': float(metrics.get('wrmse', np.nan)),
                'drt_shape_error': float(shape_metrics['normalized_shape_error']) if shape_metrics else np.nan,
                'drt_cap_shape_error': float(shape_metrics['cap_shape_error']) if shape_metrics else np.nan,
                'drt_ind_shape_error': float(shape_metrics['ind_shape_error']) if shape_metrics else np.nan,
                'optimizer_success': result.get('optimizer_success', True),
                'optimizer_message': result.get('optimizer_message', ''),
            })
        if progress_callback:
            progress_callback(run_index + 1, int(repeat_count), runs[-1])

        if compare_eis_only and fit_config['constraint_mode'] != 'EIS Only (Legacy)':
            baseline_started = time.perf_counter()
            baseline_error = ''
            baseline_result = None
            for attempt in range(int(retries) + 1):
                try:
                    baseline_result = fit_callable(
                        prior_params, freqs, z_exp, induct_used,
                        fit_config['fit_method'], 'EIS Only (Legacy)',
                        n_window=fit_config['n_window'], n_prior_weight=0.0,
                        tau_window_decades=fit_config['tau_window_decades'],
                        tau_prior_weight=0.0, r_prior_weight=0.0,
                        downsample_target=fit_config.get('downsample_target', 0),
                        initial_params=initial,
                        optimizer_seed=int(random_seed) + run_index + attempt,
                    )
                    break
                except Exception as exc:
                    baseline_error = str(exc)
            baseline_elapsed = time.perf_counter() - baseline_started
            if baseline_result is None:
                baseline_runs.append({
                    'run': run_index + 1, 'success': False, 'error': baseline_error,
                    'elapsed_s': baseline_elapsed, 'initial_params': initial,
                })
            else:
                baseline_params = normalize_branch_order(baseline_result['fit_params'])
                baseline_metrics = baseline_result.get('error_metrics', {})
                baseline_shape = None
                if fit_config.get('drt_tau') is not None and fit_config.get('drt_gamma') is not None:
                    try:
                        baseline_shape = calculate_drt_shape_metrics(
                            fit_config['drt_tau'], fit_config['drt_gamma'], baseline_params
                        )
                    except (ValueError, FloatingPointError):
                        baseline_shape = None
                baseline_runs.append({
                    'run': run_index + 1, 'success': True, 'error': '',
                    'elapsed_s': baseline_elapsed, 'initial_params': initial,
                    'fit_params': baseline_params,
                    'rmse': float(baseline_metrics.get('rmse', np.nan)),
                    'wrmse': float(baseline_metrics.get('wrmse', np.nan)),
                    'drt_shape_error': float(baseline_shape['normalized_shape_error']) if baseline_shape else np.nan,
                    'optimizer_success': baseline_result.get('optimizer_success', True),
                    'optimizer_message': baseline_result.get('optimizer_message', ''),
                })
            if progress_callback:
                progress_callback(run_index + 1, int(repeat_count), runs[-1])
    result = {
        'runs': runs,
        'summary': summarize_runs(runs, parameter_names, reference_params=fit_config.get('reference_params')),
        'requested_runs': int(repeat_count),
        'completed_runs': len(runs),
        'successful_runs': sum(bool(run.get('success')) for run in runs),
        'failed_runs': sum(not bool(run.get('success')) for run in runs),
        'cancelled': len(runs) < int(repeat_count),
        'random_seed': int(random_seed),
        'parameter_settings': copy.deepcopy(parameter_settings),
        'fit_config': copy.deepcopy(fit_config),
        'test_mode': test_mode,
        'selected_method': fit_config['constraint_mode'],
        'compare_eis_only': bool(compare_eis_only and fit_config['constraint_mode'] != 'EIS Only (Legacy)'),
    }
    if baseline_runs:
        result.update({
            'baseline_runs': baseline_runs,
            'baseline_summary': summarize_runs(
                baseline_runs, parameter_names, reference_params=fit_config.get('reference_params')
            ),
            'baseline_successful_runs': sum(bool(run.get('success')) for run in baseline_runs),
            'baseline_failed_runs': sum(not bool(run.get('success')) for run in baseline_runs),
        })
    return result


def export_repeatability_results(result, directory):
    os.makedirs(directory, exist_ok=True)
    raw_path = os.path.join(directory, 'repeatability_raw_runs.csv')
    report_path = os.path.join(directory, 'repeatability_report.csv')
    parameter_names = [item['parameter'] for item in result['summary']]
    with open(raw_path, 'w', newline='', encoding='utf-8-sig') as handle:
        writer = csv.writer(handle)
        writer.writerow([
            'run', 'success', 'elapsed_s', 'rmse', 'wrmse',
            'drt_shape_error', 'drt_cap_shape_error', 'drt_ind_shape_error',
            'optimizer_success', 'error'
        ] + parameter_names)
        for run in result['runs']:
            fitted = run.get('fit_params', {})
            writer.writerow([
                run['run'], run['success'], run['elapsed_s'], run.get('rmse', np.nan), run.get('wrmse', np.nan),
                run.get('drt_shape_error', np.nan), run.get('drt_cap_shape_error', np.nan),
                run.get('drt_ind_shape_error', np.nan), run.get('optimizer_success', False), run.get('error', '')
            ] + [fitted.get(key, np.nan) for key in parameter_names])
    with open(report_path, 'w', newline='', encoding='utf-8-sig') as handle:
        writer = csv.writer(handle)
        writer.writerow(['### TEST METADATA ###'])
        writer.writerow(['field', 'value'])
        metadata = [
            ('test_mode', result.get('test_mode', 'Initialization Robustness')),
            ('selected_method', result.get('selected_method', '')),
            ('random_seed', result.get('random_seed', '')),
            ('matched_eis_only_comparison', result.get('compare_eis_only', False)),
            ('requested_runs', result.get('requested_runs', '')),
            ('completed_runs', result.get('completed_runs', len(result.get('runs', [])))),
            ('successful_runs', result.get('successful_runs', '')),
            ('failed_runs', result.get('failed_runs', '')),
            ('cancelled', result.get('cancelled', False)),
        ]
        writer.writerows(metadata)

        writer.writerow([])
        writer.writerow(['### INITIAL PARAMETER SETTINGS ###'])
        setting_fields = ['key', 'base_value', 'distribution', 'magnitude', 'lower', 'upper', 'enabled']
        writer.writerow(setting_fields)
        for item in result['parameter_settings']:
            writer.writerow([item.get(key) for key in setting_fields])

        writer.writerow([])
        writer.writerow(['### SELECTED METHOD PARAMETER SUMMARY ###'])
        summary_fields = list(result['summary'][0].keys()) if result['summary'] else ['parameter']
        writer.writerow(summary_fields)
        for item in result['summary']:
            writer.writerow([item.get(key) for key in summary_fields])

        if result.get('baseline_summary'):
            writer.writerow([])
            writer.writerow(['### EIS ONLY PARAMETER SUMMARY ###'])
            baseline_fields = list(result['baseline_summary'][0].keys())
            writer.writerow(baseline_fields)
            for item in result['baseline_summary']:
                writer.writerow([item.get(key) for key in baseline_fields])

        writer.writerow([])
        writer.writerow(['### FAILED RUNS ###'])
        writer.writerow(['method', 'run', 'elapsed_s', 'error'])
        for method, runs in (
            ('selected_method', result.get('runs', [])),
            ('eis_only', result.get('baseline_runs', [])),
        ):
            for run in runs:
                if not run.get('success'):
                    writer.writerow([
                        method, run['run'], run.get('elapsed_s', np.nan), run.get('error', '')
                    ])
    paths = {'raw': raw_path, 'report': report_path}
    if result.get('baseline_runs'):
        baseline_raw_path = os.path.join(directory, 'repeatability_eis_only_raw_runs.csv')
        with open(baseline_raw_path, 'w', newline='', encoding='utf-8-sig') as handle:
            writer = csv.writer(handle)
            writer.writerow([
                'run', 'success', 'elapsed_s', 'rmse', 'wrmse', 'drt_shape_error',
                'optimizer_success', 'error'
            ] + parameter_names)
            for run in result['baseline_runs']:
                fitted = run.get('fit_params', {})
                writer.writerow([
                    run['run'], run['success'], run.get('elapsed_s', np.nan), run.get('rmse', np.nan),
                    run.get('wrmse', np.nan), run.get('drt_shape_error', np.nan),
                    run.get('optimizer_success', False), run.get('error', '')
                ] + [fitted.get(key, np.nan) for key in parameter_names])
        paths['eis_only_raw'] = baseline_raw_path
    return paths


def create_repeatability_zip(file_paths, zip_path, result=None, data_filename=None):
    """Create one portable ZIP package from repeatability export files.

    ``file_paths`` may be either the mapping returned by
    :func:`export_repeatability_results` or any iterable of file paths. Only
    basenames are stored, so the archive never exposes local absolute paths.
    """
    if hasattr(file_paths, 'values'):
        paths = list(file_paths.values())
    else:
        paths = list(file_paths)
    if not paths:
        raise ValueError('No repeatability export files were provided.')

    missing = [path for path in paths if not os.path.isfile(path)]
    if missing:
        raise FileNotFoundError(f'Repeatability export file not found: {missing[0]}')

    archive_names = [os.path.basename(path) for path in paths]
    if len(archive_names) != len(set(archive_names)):
        raise ValueError('Repeatability export files must have unique filenames.')

    zip_path = os.path.abspath(os.fspath(zip_path))
    if not zip_path.lower().endswith('.zip'):
        zip_path += '.zip'
    parent = os.path.dirname(zip_path)
    os.makedirs(parent, exist_ok=True)

    result = result or {}
    manifest_lines = [
        'AutoEIS2ECM v1.3 - Repeatability Test Export Package',
        '',
        f"Data file: {data_filename or 'Not recorded'}",
        f"Test mode: {result.get('test_mode', 'Not recorded')}",
        f"Random seed: {result.get('random_seed', 'Not recorded')}",
        f"Requested runs: {result.get('requested_runs', 'Not recorded')}",
        f"Completed runs: {result.get('completed_runs', 'Not recorded')}",
        f"Successful runs: {result.get('successful_runs', 'Not recorded')}",
        f"Failed runs: {result.get('failed_runs', 'Not recorded')}",
        '',
        'Included files:',
    ]
    manifest_lines.extend(f'- {name}' for name in sorted(archive_names))
    manifest_lines.extend([
        '',
        'Package layout:',
        '- repeatability_report.csv combines metadata, initial-value settings, parameter summaries, and failures.',
        '- repeatability_raw_runs.csv contains the selected method result from every run.',
        '- repeatability_eis_only_raw_runs.csv is included only when the matched comparison is enabled.',
        '',
        'CSV files use UTF-8 encoding with a BOM for spreadsheet compatibility.',
        'PNG figures are exported at 300 dpi when the results dialog is available.',
    ])

    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode='wb', prefix='.repeatability_', suffix='.zip.tmp', dir=parent, delete=False
        ) as handle:
            temporary_path = handle.name
        with zipfile.ZipFile(temporary_path, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
            for path, archive_name in zip(paths, archive_names):
                archive.write(path, arcname=archive_name)
            archive.writestr('README.txt', '\n'.join(manifest_lines) + '\n')
        os.replace(temporary_path, zip_path)
        temporary_path = None
    finally:
        if temporary_path and os.path.exists(temporary_path):
            os.remove(temporary_path)
    return zip_path
