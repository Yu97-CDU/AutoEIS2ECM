# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import numpy as np
from scipy.optimize import differential_evolution, least_squares

from .ecm_model import (
    calc_Z_model,
    estimate_eis_polarization_resistance,
    objective_func_de,
    objective_func_de_with_zarc_priors,
    residuals,
    residuals_with_zarc_priors,
)
from .metrics import calculate_error_metrics, summarize_metrics


def _bound_fraction(value, lower, upper, log_scale=False):
    if not (np.isfinite(value) and np.isfinite(lower) and np.isfinite(upper)) or upper == lower:
        return np.nan
    if log_scale:
        if value <= 0 or lower <= 0 or upper <= 0:
            return np.nan
        value, lower, upper = np.log10(value), np.log10(lower), np.log10(upper)
    return float((value - lower) / (upper - lower))


def _bound_flag(fraction):
    if not np.isfinite(fraction):
        return ""
    if fraction <= 0.05:
        return "near lower bound"
    if fraction >= 0.95:
        return "near upper bound"
    return ""


def build_fit_diagnostics(prior_params, fit_params):
    specs = {item.get('label'): item for item in fit_params.get('zarc_prior_specs', [])}
    diagnostics = []
    for kind, prefix in [('cap', 'C'), ('ind', 'I')]:
        for i in range(fit_params.get(f'num_{kind}', 0)):
            idx = i + 1
            label = f'{prefix}{idx}'
            R_drt = float(prior_params.get(f'R_{kind}{idx}', np.nan))
            R_fit = float(fit_params.get(f'R_{kind}{idx}', np.nan))
            tau_drt = float(prior_params.get(f'tau_{kind}{idx}', np.nan))
            tau_fit = float(fit_params.get(f'tau_{kind}{idx}', np.nan))
            n_drt = float(prior_params.get(f'n_{kind}{idx}', np.nan))
            n_fit = float(fit_params.get(f'n_{kind}{idx}', np.nan))
            spec = specs.get(label, {})

            if kind == 'cap':
                r_lower = 0.0
                r_upper = max(1e-6, max(0.0, R_drt) * 5.0)
            else:
                r_guess = min(-1e-6, R_drt)
                r_lower = r_guess * 5.0
                r_upper = r_guess * 0.2

            r_fraction = _bound_fraction(R_fit, r_lower, r_upper)
            tau_fraction = _bound_fraction(
                tau_fit,
                spec.get('tau_lower', np.nan),
                spec.get('tau_upper', np.nan),
                log_scale=True
            )
            n_fraction = _bound_fraction(
                n_fit,
                spec.get('n_lower', np.nan),
                spec.get('n_upper', np.nan)
            )
            r_ratio = R_fit / R_drt if np.isfinite(R_fit) and np.isfinite(R_drt) and abs(R_drt) > np.finfo(float).eps else np.nan
            tau_ratio = tau_fit / tau_drt if np.isfinite(tau_fit) and np.isfinite(tau_drt) and tau_drt > 0 else np.nan

            warnings = []
            for flag in [_bound_flag(r_fraction), _bound_flag(tau_fraction), _bound_flag(n_fraction)]:
                if flag:
                    warnings.append(flag)
            if kind == 'cap' and np.isfinite(r_ratio) and r_ratio < 0.5:
                warnings.append("cap R suppressed")
            if kind == 'ind' and np.isfinite(abs(r_ratio)) and abs(r_ratio) > 2.0:
                warnings.append("ind R amplified")

            diagnostics.append({
                'label': label,
                'kind': kind,
                'R_drt': R_drt,
                'R_fit': R_fit,
                'R_ratio': r_ratio,
                'R_bound_fraction': r_fraction,
                'tau_drt': tau_drt,
                'tau_fit': tau_fit,
                'tau_ratio': tau_ratio,
                'tau_bound_fraction': tau_fraction,
                'n_drt': n_drt,
                'n_fit': n_fit,
                'n_delta': n_fit - n_drt if np.isfinite(n_fit) and np.isfinite(n_drt) else np.nan,
                'n_bound_fraction': n_fraction,
                'warnings': "; ".join(warnings)
            })
    return diagnostics


def _mode_flags(selected_constraint_mode):
    use_n_tau = selected_constraint_mode != "EIS Only (Legacy)"
    use_r_area = selected_constraint_mode == "DRT n/tau + weak R area"
    if use_r_area:
        constraint_mode = "EIS + DRT n/tau + weak R area"
    elif use_n_tau:
        constraint_mode = "EIS + DRT n/tau bounds/prior"
    else:
        constraint_mode = "EIS Only (Rollback)"
    return use_n_tau, use_n_tau, use_r_area, constraint_mode


def fit_ecm_from_drt_priors(
    params,
    freqs_all,
    Z_exp_all,
    induct_used,
    fit_method,
    selected_constraint_mode,
    n_window=0.08,
    n_prior_weight=0.05,
    tau_window_decades=0.50,
    tau_prior_weight=0.01,
    r_prior_weight=0.02,
    downsample_target=0,
    initial_params=None,
    optimizer_seed=42,
):
    # DRT priors define physical targets/bounds; initial_params only defines p0.
    initial_params = params if initial_params is None else initial_params
    num_cap = params['num_cap']
    num_ind = params['num_ind']
    use_zarc_n_constraint, use_zarc_tau_constraint, use_zarc_r_prior, constraint_mode = _mode_flags(selected_constraint_mode)
    r_prior_weight = max(0.0, float(r_prior_weight)) if use_zarc_r_prior else 0.0
    tau_bound_factor = 10.0 ** tau_window_decades

    eq_parts = ["R_ohm"]
    if induct_used:
        eq_parts.append("L")
    for i in range(num_cap):
        eq_parts.append(f"ZARC_C{i+1}")
    for i in range(num_ind):
        eq_parts.append(f"ZARC_I{i+1}")
    model_equation = " + ".join(eq_parts)

    cnls_valid_mask = np.ones(len(freqs_all), dtype=bool)
    if not induct_used:
        for i in range(len(freqs_all)):
            if Z_exp_all[i].imag <= 0:
                cnls_valid_mask[:i] = False
                break

    freqs_fit = freqs_all[cnls_valid_mask]
    Z_exp_fit = Z_exp_all[cnls_valid_mask]
    rpol_info = estimate_eis_polarization_resistance(Z_exp_fit, freqs_fit)
    rpol_eis_limit = rpol_info['value']

    downsample_message = ""
    if downsample_target > 0 and len(freqs_fit) > downsample_target:
        indices = np.linspace(0, len(freqs_fit) - 1, downsample_target, dtype=int)
        f_fit_subset = freqs_fit[indices]
        Z_fit_subset = Z_exp_fit[indices]
        downsample_message = f">> Downsampled from {len(freqs_fit)} to {downsample_target} points for speed.\n"
    else:
        f_fit_subset = freqs_fit
        Z_fit_subset = Z_exp_fit

    p0, b_low, b_high = [], [], []
    zarc_prior_specs = []

    r_ohm_prior = max(0.0, float(np.atleast_1d(params['R_ohm'])[0]))
    r_ohm_initial = max(0.0, float(np.atleast_1d(initial_params.get('R_ohm', r_ohm_prior))[0]))
    p0.append(r_ohm_initial)
    b_low.append(max(0.0, r_ohm_prior - 1e-4))
    b_high.append(r_ohm_prior + 1e-4)

    if induct_used:
        L_prior = max(0.0, float(np.atleast_1d(params['L'])[0]))
        L_initial = max(0.0, float(np.atleast_1d(initial_params.get('L', L_prior))[0]))
        p0.append(L_initial)
        b_low.append(0.0)
        b_high.append(max(1e-6, L_prior * 10.0))

    for i in range(num_cap):
        R_prior = max(0.0, params[f'R_cap{i+1}'])
        tau_prior = max(1e-12, params[f'tau_cap{i+1}'])
        R_initial = max(0.0, initial_params.get(f'R_cap{i+1}', R_prior))
        tau_initial = max(1e-12, initial_params.get(f'tau_cap{i+1}', tau_prior))
        r_index = len(p0)
        tau_index = len(p0) + 1
        n_index = len(p0) + 2
        n_drt = float(np.clip(params[f'n_cap{i+1}'], 0.3, 0.995))
        if use_zarc_n_constraint:
            n_low = max(0.3, n_drt - n_window)
            n_high = min(0.995, n_drt + n_window)
        else:
            n_low, n_high = 0.3, 1.0
        n_initial = float(initial_params.get(f'n_cap{i+1}', n_drt))
        n_guess = np.clip(n_initial, n_low, n_high)
        R_low, R_high = 0.0, max(1e-6, R_prior * 5.0)
        if use_zarc_tau_constraint:
            tau_low, tau_high = tau_prior / tau_bound_factor, tau_prior * tau_bound_factor
        else:
            tau_low, tau_high = tau_prior * 0.05, tau_prior * 20.0

        p0.extend([R_initial, tau_initial, n_guess])
        b_low.extend([R_low, tau_low, n_low])
        b_high.extend([R_high, tau_high, n_high])
        if use_zarc_n_constraint or use_zarc_tau_constraint or use_zarc_r_prior:
            spec = {'label': f'C{i+1}', 'kind': 'cap'}
            if use_zarc_r_prior:
                spec.update({'r_index': r_index, 'r_target': R_prior, 'r_lower': R_low, 'r_upper': R_high, 'r_scale_floor': 1e-9})
            if use_zarc_n_constraint:
                spec.update({'n_index': n_index, 'n_target': n_drt, 'n_lower': n_low, 'n_upper': n_high, 'n_window': n_window})
            if use_zarc_tau_constraint:
                spec.update({'tau_index': tau_index, 'tau_target': tau_prior, 'tau_lower': tau_low, 'tau_upper': tau_high, 'tau_window_decades': tau_window_decades})
            zarc_prior_specs.append(spec)

    for i in range(num_ind):
        r_dr_prior = params[f'R_ind{i+1}']
        tau_dr_prior = params[f'tau_ind{i+1}']
        r_prior_safe = min(-1e-6, r_dr_prior)
        tau_prior_safe = max(1e-6, tau_dr_prior)
        r_initial_safe = min(-1e-6, initial_params.get(f'R_ind{i+1}', r_prior_safe))
        tau_initial_safe = max(1e-6, initial_params.get(f'tau_ind{i+1}', tau_prior_safe))
        r_lower = r_prior_safe * 5.0
        r_upper = r_prior_safe * 0.2
        r_index = len(p0)
        tau_index = len(p0) + 1
        n_index = len(p0) + 2
        if use_zarc_tau_constraint:
            tau_lower = tau_prior_safe / tau_bound_factor
            tau_upper = tau_prior_safe * tau_bound_factor
        else:
            tau_lower = tau_prior_safe * 0.1
            tau_upper = tau_prior_safe * 10.0
        n_drt = float(np.clip(params[f'n_ind{i+1}'], 0.55, 0.995))
        if use_zarc_n_constraint:
            n_lower_safe = max(0.55, n_drt - n_window)
            n_upper_safe = min(0.995, n_drt + n_window)
        else:
            n_lower_safe = 0.75
            n_upper_safe = 1.0
        n_initial = float(initial_params.get(f'n_ind{i+1}', n_drt))
        n_guess_safe = np.clip(n_initial, n_lower_safe, n_upper_safe)

        p0.extend([r_initial_safe, tau_initial_safe, n_guess_safe])
        b_low.extend([r_lower, tau_lower, n_lower_safe])
        b_high.extend([r_upper, tau_upper, n_upper_safe])
        if use_zarc_n_constraint or use_zarc_tau_constraint or use_zarc_r_prior:
            spec = {'label': f'I{i+1}', 'kind': 'ind'}
            if use_zarc_r_prior:
                spec.update({'r_index': r_index, 'r_target': r_prior_safe, 'r_lower': r_lower, 'r_upper': r_upper, 'r_scale_floor': 1e-9})
            if use_zarc_n_constraint:
                spec.update({'n_index': n_index, 'n_target': n_drt, 'n_lower': n_lower_safe, 'n_upper': n_upper_safe, 'n_window': n_window})
            if use_zarc_tau_constraint:
                spec.update({'tau_index': tau_index, 'tau_target': tau_prior_safe, 'tau_lower': tau_lower, 'tau_upper': tau_upper, 'tau_window_decades': tau_window_decades})
            zarc_prior_specs.append(spec)

    p0 = np.clip(p0, b_low, b_high)
    use_zarc_priors = bool(zarc_prior_specs)
    if "CNLS" in fit_method:
        residual_func = residuals_with_zarc_priors if use_zarc_priors else residuals
        residual_args = (
            f_fit_subset, Z_fit_subset, induct_used, num_cap, num_ind,
            zarc_prior_specs,
            n_prior_weight if use_zarc_n_constraint else 0.0,
            tau_prior_weight if use_zarc_tau_constraint else 0.0,
            r_prior_weight
        ) if use_zarc_priors else (f_fit_subset, Z_fit_subset, induct_used, num_cap, num_ind)
        res = least_squares(residual_func, p0, bounds=(b_low, b_high), args=residual_args, loss='soft_l1', max_nfev=2000)
        p_opt = res.x
    else:
        objective_func = objective_func_de_with_zarc_priors if use_zarc_priors else objective_func_de
        objective_args = (
            f_fit_subset, Z_fit_subset, induct_used, num_cap, num_ind,
            zarc_prior_specs,
            n_prior_weight if use_zarc_n_constraint else 0.0,
            tau_prior_weight if use_zarc_tau_constraint else 0.0,
            r_prior_weight
        ) if use_zarc_priors else (f_fit_subset, Z_fit_subset, induct_used, num_cap, num_ind)
        res = differential_evolution(
            objective_func, bounds=list(zip(b_low, b_high)), args=objective_args,
            strategy='best1bin', maxiter=800, popsize=15, tol=1e-4,
            mutation=(0.5, 1.0), recombination=0.7, workers=1, seed=optimizer_seed
        )
        p_opt = res.x

    fit_params = {
        'R_ohm': p_opt[0],
        'L': p_opt[1] if induct_used else 0,
        'num_cap': num_cap,
        'num_ind': num_ind,
        'constraint_mode': constraint_mode,
        'zarc_n_constraint_enabled': use_zarc_n_constraint,
        'zarc_n_window': n_window,
        'zarc_n_prior_weight': n_prior_weight,
        'zarc_tau_constraint_enabled': use_zarc_tau_constraint,
        'zarc_tau_window_decades': tau_window_decades,
        'zarc_tau_prior_weight': tau_prior_weight,
        'zarc_r_area_constraint_enabled': use_zarc_r_prior,
        'zarc_r_prior_weight': r_prior_weight,
        'zarc_prior_specs': zarc_prior_specs,
        'rpol_eis_limit': rpol_eis_limit,
        'rpol_method': rpol_info.get('method', ''),
        'rpol_r_high': rpol_info.get('r_high', np.nan),
        'rpol_r_low': rpol_info.get('r_low', np.nan),
        'rpol_num_intercepts': rpol_info.get('num_intercepts', 0)
    }
    offset = 2 if induct_used else 1
    for i in range(num_cap):
        fit_params[f'R_cap{i+1}'] = p_opt[offset]
        fit_params[f'tau_cap{i+1}'] = p_opt[offset + 1]
        fit_params[f'n_cap{i+1}'] = p_opt[offset + 2]
        offset += 3
    for i in range(num_ind):
        fit_params[f'R_ind{i+1}'] = p_opt[offset]
        fit_params[f'tau_ind{i+1}'] = p_opt[offset + 1]
        fit_params[f'n_ind{i+1}'] = p_opt[offset + 2]
        offset += 3

    Z_cnls_full = calc_Z_model(p_opt, freqs_all, induct_used, num_cap, num_ind)
    Z_cnls_full[~cnls_valid_mask] = complex(np.nan, np.nan)
    Z_cnls_valid = calc_Z_model(p_opt, freqs_fit, induct_used, num_cap, num_ind)
    metrics_valid = calculate_error_metrics(Z_cnls_valid, Z_exp_fit, num_params=len(p_opt))
    err_re_full = np.full(len(freqs_all), np.nan)
    err_im_full = np.full(len(freqs_all), np.nan)
    err_re_full[cnls_valid_mask] = metrics_valid['err_re_array']
    err_im_full[cnls_valid_mask] = metrics_valid['err_im_array']
    error_metrics = dict(metrics_valid)
    error_metrics['err_re_array'] = err_re_full
    error_metrics['err_im_array'] = err_im_full

    fit_diagnostics = build_fit_diagnostics(params, fit_params)
    fit_params['fit_diagnostics'] = fit_diagnostics
    rpol_ecm = sum(max(0.0, fit_params.get(f'R_cap{i+1}', 0.0)) for i in range(num_cap))
    fit_params['rpol_ecm'] = rpol_ecm
    if np.isfinite(rpol_eis_limit) and rpol_eis_limit > np.finfo(float).eps:
        fit_params['rpol_ratio'] = rpol_ecm / rpol_eis_limit
        fit_params['rpol_rel_err'] = (rpol_ecm - rpol_eis_limit) / rpol_eis_limit

    return {
        'fit_params': fit_params,
        'Z_fit_full': Z_cnls_full,
        'error_metrics': error_metrics,
        'valid_mask': cnls_valid_mask,
        'model_equation': model_equation,
        'downsample_message': downsample_message,
        'induct_used': induct_used,
        'fit_method': fit_method,
        'n_window': n_window,
        'n_prior_weight': n_prior_weight,
        'tau_window_decades': tau_window_decades,
        'tau_prior_weight': tau_prior_weight,
        'r_prior_weight': r_prior_weight,
        'optimizer_success': bool(getattr(res, 'success', True)),
        'optimizer_message': str(getattr(res, 'message', '')),
        'optimizer_nfev': int(getattr(res, 'nfev', 0)),
    }


def format_ecm_fit_report(result):
    fit_params = result['fit_params']
    fit_method = result['fit_method']
    induct_used = result['induct_used']
    out_str = "========= STEP 2: Exact ECM Results =========\n"
    out_str += f"Model Assembled: Z = {result['model_equation']}\n"
    out_str += f"Fitting target: {fit_params['constraint_mode']}\n"
    if fit_params.get('zarc_n_constraint_enabled', False):
        out_str += f"ZARC n constraint: DRT n +/- {fit_params['zarc_n_window']:.3f}, prior weight = {fit_params['zarc_n_prior_weight']:.2f}\n"
    if fit_params.get('zarc_tau_constraint_enabled', False):
        out_str += f"ZARC tau constraint: log10(tau/tau_DRT) +/- {fit_params['zarc_tau_window_decades']:.3f} decades, prior weight = {fit_params['zarc_tau_prior_weight']:.2f}\n"
    if fit_params.get('zarc_r_area_constraint_enabled', False):
        out_str += f"ZARC R-area preservation: weak prior weight = {fit_params['zarc_r_prior_weight']:.3f}\n"
    if np.isfinite(fit_params.get('rpol_eis_limit', np.nan)):
        out_str += f"EIS Rpol reference: {fit_params['rpol_eis_limit']:.6e} Ohm.cm2\n"
        out_str += f"Rpol method: {fit_params.get('rpol_method', '')}\n"
        out_str += f"R_high/R_low intercepts: {fit_params.get('rpol_r_high', np.nan):.6e} / {fit_params.get('rpol_r_low', np.nan):.6e} Ohm.cm2\n"
    if not induct_used:
        out_str += "* Note: High-frequency inductive data excluded.\n"
    out_str += "-" * 48 + "\n"
    out_str += f"R_ohm = {fit_params['R_ohm']:.6e} Ohm.cm2\n"
    if induct_used:
        out_str += f"L_hf  = {fit_params['L']:.6e} H.cm2\n"
    out_str += "-" * 48 + "\n"

    spec_by_label = {item['label']: item for item in fit_params.get('zarc_prior_specs', [])}
    for i in range(fit_params['num_cap']):
        R = fit_params[f'R_cap{i+1}']
        tau = fit_params[f'tau_cap{i+1}']
        n = fit_params[f'n_cap{i+1}']
        prior_extra = _format_prior_extra(spec_by_label.get(f'C{i+1}'))
        out_str += f"[{fit_method[:4]} C-Peak {i+1}] R={R:.2e} | n={n:.3f}{prior_extra} | f={1/(2*np.pi*tau):.2f}Hz\n"
    for i in range(fit_params['num_ind']):
        R = fit_params[f'R_ind{i+1}']
        tau = fit_params[f'tau_ind{i+1}']
        n = fit_params[f'n_ind{i+1}']
        prior_extra = _format_prior_extra(spec_by_label.get(f'I{i+1}'))
        out_str += f"[{fit_method[:4]} I-Peak {i+1}] R={R:.2e} | n={n:.3f}{prior_extra} | f={1/(2*np.pi*tau):.2f}Hz\n"

    if fit_params.get('fit_diagnostics', []):
        out_str += "\n========= ZARC Fit Diagnostics =========\n"
        out_str += "Element | Rfit/Rdrt | tau_fit/tau_DRT | n_fit-n_DRT | warning\n"
        for item in fit_params['fit_diagnostics']:
            out_str += f"{item['label']:>3} | {item['R_ratio']:.3f} | {item['tau_ratio']:.3f} | {item['n_delta']:.3e} | {item['warnings']}\n"
        if any(item['warnings'] for item in fit_params['fit_diagnostics']):
            out_str += "Review flagged elements before interpreting ECM-DRT decomposition.\n"

    out_str += f"ECM Rpol sum(R_cap) = {fit_params.get('rpol_ecm', np.nan):.6e} Ohm.cm2\n"
    if np.isfinite(fit_params.get('rpol_ratio', np.nan)):
        out_str += f"ECM/EIS Rpol ratio = {fit_params['rpol_ratio']:.4f} | relative error = {100*fit_params.get('rpol_rel_err', np.nan):.2f}%\n"
        if abs(fit_params.get('rpol_rel_err', 0.0)) > 0.05:
            out_str += "Warning: ECM Rpol deviates from measured EIS Rpol by more than 5%; inspect peak count, n constraint, and excluded points.\n"

    metrics = result['error_metrics']
    out_str += "\n========= STEP 3: Error & Validation =========\n"
    out_str += summarize_metrics(metrics)
    out_str += f"AIC                   = {metrics['aic']:.3f}\n"
    out_str += f"BIC                   = {metrics['bic']:.3f}\n"
    out_str += "\nECM-DRT decomposition is available. Toggle it to compare fitted ZARC elements with the EIS-DRT curve.\n"
    out_str += "When decomposition is shown, click legend entries to hide/show individual ECM-DRT curves.\n"
    return out_str


def _format_prior_extra(spec):
    if not spec:
        return ""
    prior_extra = ""
    if 'r_target' in spec:
        prior_extra += f" | R_DRT={spec['r_target']:.2e}"
    if 'n_target' in spec:
        prior_extra += f" | n_DRT={spec['n_target']:.3f} [{spec['n_lower']:.3f},{spec['n_upper']:.3f}]"
    if 'tau_target' in spec:
        prior_extra += f" | tau_DRT={spec['tau_target']:.2e}s [{spec['tau_lower']:.2e},{spec['tau_upper']:.2e}]"
    return prior_extra
