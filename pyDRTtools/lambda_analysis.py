# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import numpy as np

from . import runs
from .metrics import calculate_error_metrics
from .peak_extraction import extract_extended_ecm_params

LAMBDA_SENSITIVITY_FACTORS = np.array([1e-2, 1e-1, 1.0, 1e1, 1e2], dtype=float)

def describe_lambda_strategy(cv_type):
    descriptions = {
        'GCV': 'GCV balances residual error and DRT smoothness by minimizing predictive error.',
        'mGCV': 'mGCV is a more conservative GCV variant and usually favors smoother DRT curves.',
        'rGCV': 'rGCV is a robust GCV variant intended to reduce sensitivity to noisy points.',
        'LC': 'LC selects lambda near the L-curve corner between residual norm and regularization norm.',
        'Custom': 'Custom uses the user-entered lambda value for reproducible or stress-test runs.'
    }
    return descriptions.get(cv_type, descriptions['GCV'])

def run_lambda_sensitivity(
    freqs,
    Z_exp,
    base_lambda,
    induct_used,
    max_ind_peaks,
    prominence_threshold,
    drt_sign_mode='low_frequency_nonpositive',
    negative_tau_start='auto',
):
    rows = []
    dominant_R = []
    dominant_log_tau = []
    peak_counts = []
    resolved_boundary = None

    for factor in LAMBDA_SENSITIVITY_FACTORS:
        lambda_value = float(base_lambda * factor)
        entry = runs.EIS_object(np.asarray(freqs), np.asarray(Z_exp).real, np.asarray(Z_exp).imag)
        entry.drt_sign_mode = drt_sign_mode
        entry.negative_tau_start = negative_tau_start
        runs.simple_run(
            entry,
            rbf_type='Gaussian',
            data_used='Combined Re-Im Data',
            induct_used=induct_used,
            cv_type='custom',
            reg_param=lambda_value
        )
        current_boundary = dict(entry.drt_constraint_metadata)
        if resolved_boundary is None:
            resolved_boundary = current_boundary
        elif not np.isclose(
            current_boundary['negative_tau_start'],
            resolved_boundary['negative_tau_start'],
            rtol=1e-12,
            atol=0.0,
        ):
            raise RuntimeError("Automatic fourth-quadrant boundary changed during lambda sensitivity")
        params = extract_extended_ecm_params(
            entry.out_tau_vec,
            entry.gamma,
            entry.R,
            entry.L,
            prominence_threshold=prominence_threshold,
            max_ind_peaks=max_ind_peaks
        )
        metrics = calculate_error_metrics(entry.mu_Z_re + 1j * entry.mu_Z_im, entry.Z_exp)
        cap_R = [params.get(f'R_cap{i+1}', np.nan) for i in range(params.get('num_cap', 0))]
        if cap_R:
            dom_idx = int(np.nanargmax(np.abs(cap_R)))
            dom_R = float(cap_R[dom_idx])
            dom_tau = float(params[f'tau_cap{dom_idx+1}'])
        else:
            dom_R = np.nan
            dom_tau = np.nan

        rows.append({
            'factor': factor,
            'lambda': lambda_value,
            'num_cap': params.get('num_cap', 0),
            'num_ind': params.get('num_ind', 0),
            'dominant_R': dom_R,
            'dominant_tau': dom_tau,
            'dominant_freq': 1 / (2 * np.pi * dom_tau) if np.isfinite(dom_tau) and dom_tau > 0 else np.nan,
            'rmse': metrics['rmse'],
            'wrmse': metrics['wrmse'],
            'mean_err_re': metrics['mean_err_re'],
            'mean_err_im': metrics['mean_err_im']
        })
        peak_counts.append(params.get('num_cap', 0) + params.get('num_ind', 0))
        if np.isfinite(dom_R):
            dominant_R.append(dom_R)
        if np.isfinite(dom_tau) and dom_tau > 0:
            dominant_log_tau.append(np.log10(dom_tau))

    R_stability = np.nan
    tau_stability = np.nan
    if len(dominant_R) >= 2 and abs(np.mean(dominant_R)) > np.finfo(float).eps:
        R_stability = float(np.std(dominant_R) / abs(np.mean(dominant_R)))
    if len(dominant_log_tau) >= 2:
        tau_stability = float(np.std(dominant_log_tau))

    return {
        'base_lambda': base_lambda,
        'drt_sign_mode': drt_sign_mode,
        'negative_tau_start': float(resolved_boundary['negative_tau_start']),
        'boundary_source': resolved_boundary.get('boundary_source', ''),
        'crossover_frequency_hz': resolved_boundary.get('crossover_frequency_hz', np.nan),
        'terminal_fourth_quadrant_point_count': resolved_boundary.get(
            'terminal_fourth_quadrant_point_count', 0
        ),
        'factors': LAMBDA_SENSITIVITY_FACTORS.copy(),
        'rows': rows,
        'R_stability': R_stability,
        'log_tau_stability': tau_stability,
        'peak_count_min': int(np.min(peak_counts)) if peak_counts else 0,
        'peak_count_max': int(np.max(peak_counts)) if peak_counts else 0
    }
