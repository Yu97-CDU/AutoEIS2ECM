# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import numpy as np
from scipy.integrate import simpson

def calc_Z_model(p, freqs, induct_used, num_cap, num_ind):
    w = 2 * np.pi * freqs
    Z = np.zeros_like(w, dtype=complex)
    R_ohm = p[0]
    Z += R_ohm
    offset = 1
    if induct_used:
        L = p[1]
        Z += 1j * w * L
        offset = 2
    for i in range(num_cap):
        R = p[offset + 3*i]
        tau = p[offset + 3*i + 1]
        n = p[offset + 3*i + 2]
        Z += R / (1 + (1j * w * tau)**n)
    offset += 3 * num_cap
    for i in range(num_ind):
        R = p[offset + 3*i]
        tau = p[offset + 3*i + 1]
        n = p[offset + 3*i + 2]
        Z += R / (1 + (1j * w * tau)**n)
    return Z

def zarc_drt_distribution(tau_grid, R, tau0, n):
    """Analytical DRT of a ZARC element on the supplied tau grid."""
    tau_grid = np.asarray(tau_grid, dtype=float)
    tau0 = max(float(tau0), np.finfo(float).tiny)
    R = float(R)
    n_plot = float(np.clip(n, 0.05, 0.995))
    log_ratio = np.log(tau_grid / tau0)
    numerator = R * np.sin(np.pi * n_plot)
    denominator = 2 * np.pi * (np.cosh(n_plot * log_ratio) + np.cos(np.pi * n_plot))
    gamma = numerator / denominator

    # The analytical area is R on an infinite log-tau domain. Rescale on the
    # displayed grid so visual areas remain comparable to the fitted R values.
    area = simpson(gamma, x=np.log(tau_grid))
    if np.isfinite(area) and abs(area) > np.finfo(float).eps:
        gamma = gamma * (R / area)
    return gamma

def build_ecm_drt_decomposition(tau_grid, params):
    """Build per-element and summed DRT curves for fitted/prior ECM parameters."""
    components = []
    if not params:
        return components, np.zeros_like(tau_grid, dtype=float)

    for i in range(params.get('num_cap', 0)):
        R = params.get(f'R_cap{i+1}')
        tau0 = params.get(f'tau_cap{i+1}')
        n = params.get(f'n_cap{i+1}')
        if R is None or tau0 is None or n is None:
            continue
        gamma_i = zarc_drt_distribution(tau_grid, R, tau0, n)
        components.append({
            'label': f'C{i+1}',
            'kind': 'cap',
            'R': R,
            'tau': tau0,
            'n': n,
            'gamma': gamma_i
        })

    for i in range(params.get('num_ind', 0)):
        R = params.get(f'R_ind{i+1}')
        tau0 = params.get(f'tau_ind{i+1}')
        n = params.get(f'n_ind{i+1}')
        if R is None or tau0 is None or n is None:
            continue
        gamma_i = zarc_drt_distribution(tau_grid, R, tau0, n)
        components.append({
            'label': f'I{i+1}',
            'kind': 'ind',
            'R': R,
            'tau': tau0,
            'n': n,
            'gamma': gamma_i
        })

    if components:
        gamma_sum = np.sum([item['gamma'] for item in components], axis=0)
    else:
        gamma_sum = np.zeros_like(tau_grid, dtype=float)
    return components, gamma_sum


def _normalized_shape_error(reference, reconstructed, log_tau):
    reference = np.asarray(reference, dtype=float)
    reconstructed = np.asarray(reconstructed, dtype=float)
    numerator = simpson((reconstructed - reference) ** 2, x=log_tau)
    denominator = simpson(reference ** 2, x=log_tau)
    if not np.isfinite(denominator) or denominator <= np.finfo(float).eps:
        return np.nan
    return float(np.sqrt(max(0.0, numerator) / denominator))


def _relative_area_error(reference, reconstructed, log_tau):
    reference_area = float(simpson(reference, x=log_tau))
    reconstructed_area = float(simpson(reconstructed, x=log_tau))
    if abs(reference_area) <= np.finfo(float).eps:
        relative_error = np.nan
    else:
        relative_error = (reconstructed_area - reference_area) / abs(reference_area)
    return reference_area, reconstructed_area, float(relative_error)


def _dominant_peak_shift(tau_grid, reference, reconstructed):
    if np.max(reference) <= np.finfo(float).eps or np.max(reconstructed) <= np.finfo(float).eps:
        return np.nan, np.nan, np.nan
    tau_reference = float(tau_grid[int(np.argmax(reference))])
    tau_reconstructed = float(tau_grid[int(np.argmax(reconstructed))])
    shift_decades = float(np.log10(tau_reconstructed / tau_reference))
    return tau_reference, tau_reconstructed, shift_decades


def calculate_drt_shape_metrics(tau_grid, gamma_reference, params):
    """Compare E-DRT and analytical ECM-DRT curves on the same log-tau grid.

    The errors quantify consistency with the calculated DRT, not certainty
    about a unique electrochemical mechanism.
    """
    tau_grid = np.asarray(tau_grid, dtype=float)
    gamma_reference = np.asarray(gamma_reference, dtype=float)
    valid = np.isfinite(tau_grid) & (tau_grid > 0) & np.isfinite(gamma_reference)
    if np.count_nonzero(valid) < 3:
        raise ValueError('At least three finite positive tau points are required for DRT shape metrics.')
    tau_valid = tau_grid[valid]
    gamma_reference = gamma_reference[valid]
    order = np.argsort(tau_valid)
    tau_valid = tau_valid[order]
    gamma_reference = gamma_reference[order]
    _, gamma_reconstructed = build_ecm_drt_decomposition(tau_valid, params)
    log_tau = np.log(tau_valid)

    ref_cap = np.maximum(gamma_reference, 0.0)
    fit_cap = np.maximum(gamma_reconstructed, 0.0)
    ref_ind = np.maximum(-gamma_reference, 0.0)
    fit_ind = np.maximum(-gamma_reconstructed, 0.0)
    cap_area_ref, cap_area_fit, cap_area_error = _relative_area_error(ref_cap, fit_cap, log_tau)
    ind_area_ref, ind_area_fit, ind_area_error = _relative_area_error(ref_ind, fit_ind, log_tau)
    cap_tau_ref, cap_tau_fit, cap_tau_shift = _dominant_peak_shift(tau_valid, ref_cap, fit_cap)
    ind_tau_ref, ind_tau_fit, ind_tau_shift = _dominant_peak_shift(tau_valid, ref_ind, fit_ind)

    return {
        'normalized_shape_error': _normalized_shape_error(gamma_reference, gamma_reconstructed, log_tau),
        'cap_shape_error': _normalized_shape_error(ref_cap, fit_cap, log_tau),
        'ind_shape_error': _normalized_shape_error(ref_ind, fit_ind, log_tau),
        'cap_area_reference': cap_area_ref,
        'cap_area_reconstructed': cap_area_fit,
        'cap_area_relative_error': cap_area_error,
        'ind_area_reference': ind_area_ref,
        'ind_area_reconstructed': ind_area_fit,
        'ind_area_relative_error': ind_area_error,
        'cap_dominant_tau_reference': cap_tau_ref,
        'cap_dominant_tau_reconstructed': cap_tau_fit,
        'cap_dominant_tau_shift_decades': cap_tau_shift,
        'ind_dominant_tau_reference': ind_tau_ref,
        'ind_dominant_tau_reconstructed': ind_tau_fit,
        'ind_dominant_tau_shift_decades': ind_tau_shift,
        'tau': tau_valid,
        'gamma_reference': gamma_reference,
        'gamma_reconstructed': gamma_reconstructed,
    }


def format_drt_shape_report(metrics):
    lines = [
        '========= ECM-DRT Shape Consistency =========',
        f"Normalized full-curve error = {metrics['normalized_shape_error']:.4e}",
        f"Capacitive shape error      = {metrics['cap_shape_error']:.4e}",
        f"Cap area relative error     = {metrics['cap_area_relative_error']:.3%}",
        f"Cap dominant tau shift      = {metrics['cap_dominant_tau_shift_decades']:.4f} decades",
    ]
    if np.isfinite(metrics.get('ind_shape_error', np.nan)):
        lines.extend([
            f"Inductive shape error       = {metrics['ind_shape_error']:.4e}",
            f"Ind area relative error     = {metrics['ind_area_relative_error']:.3%}",
            f"Ind dominant tau shift      = {metrics['ind_dominant_tau_shift_decades']:.4f} decades",
        ])
    lines.append('These values measure consistency with E-DRT, not mechanism certainty.')
    return '\n'.join(lines) + '\n'

def get_zarc_component_records(params):
    records = []
    for kind, prefix in [('cap', 'C'), ('ind', 'I')]:
        sign = 1.0 if kind == 'cap' else -1.0
        for i in range(params.get(f'num_{kind}', 0)):
            idx = i + 1
            records.append({
                'kind': kind,
                'idx': idx,
                'label': f'{prefix}{idx}',
                'sign': sign,
                'R_key': f'R_{kind}{idx}',
                'tau_key': f'tau_{kind}{idx}',
                'n_key': f'n_{kind}{idx}'
            })
    return records

def unpack_fit_params_to_dict(p, induct_used, num_cap, num_ind):
    fit_params = {
        'R_ohm': float(p[0]),
        'L': float(p[1]) if induct_used else 0.0,
        'num_cap': int(num_cap),
        'num_ind': int(num_ind)
    }
    offset = 2 if induct_used else 1
    for i in range(num_cap):
        fit_params[f'R_cap{i+1}'] = float(p[offset])
        fit_params[f'tau_cap{i+1}'] = float(p[offset + 1])
        fit_params[f'n_cap{i+1}'] = float(p[offset + 2])
        offset += 3
    for i in range(num_ind):
        fit_params[f'R_ind{i+1}'] = float(p[offset])
        fit_params[f'tau_ind{i+1}'] = float(p[offset + 1])
        fit_params[f'n_ind{i+1}'] = float(p[offset + 2])
        offset += 3
    return fit_params

def residuals(p, freqs, Z_exp, induct_used, num_cap, num_ind):
    Z_model = calc_Z_model(p, freqs, induct_used, num_cap, num_ind)
    weight = np.sqrt(np.abs(Z_exp))
    err_re = (Z_model.real - Z_exp.real) / weight
    err_im = (Z_model.imag - Z_exp.imag) / weight
    return np.concatenate((err_re, err_im))

def zarc_prior_residuals(
    p,
    zarc_prior_specs,
    n_prior_weight=1.0,
    tau_prior_weight=1.0,
    r_prior_weight=0.0
):
    if not zarc_prior_specs:
        return np.asarray([], dtype=float)

    out = []
    for spec in zarc_prior_specs:
        if n_prior_weight > 0 and 'n_index' in spec:
            idx = int(spec['n_index'])
            target = float(spec['n_target'])
            scale = max(float(spec.get('n_window', 0.08)), 1e-6)
            out.append(float(n_prior_weight) * (float(p[idx]) - target) / scale)

        if tau_prior_weight > 0 and 'tau_index' in spec:
            idx = int(spec['tau_index'])
            tau_fit = max(float(p[idx]), np.finfo(float).tiny)
            tau_target = max(float(spec['tau_target']), np.finfo(float).tiny)
            scale_decades = max(float(spec.get('tau_window_decades', 0.5)), 1e-6)
            out.append(float(tau_prior_weight) * np.log10(tau_fit / tau_target) / scale_decades)

        if r_prior_weight > 0 and 'r_index' in spec:
            idx = int(spec['r_index'])
            r_target = float(spec['r_target'])
            r_scale = max(abs(r_target), float(spec.get('r_scale_floor', 1e-9)))
            out.append(float(r_prior_weight) * (float(p[idx]) - r_target) / r_scale)
    return np.asarray(out, dtype=float)

def n_prior_residuals(p, n_prior_specs, n_prior_weight=1.0):
    zarc_specs = []
    for spec in n_prior_specs or []:
        zarc_specs.append({
            'n_index': spec['index'],
            'n_target': spec['target'],
            'n_window': spec.get('window', 0.08)
        })
    return zarc_prior_residuals(p, zarc_specs, n_prior_weight=n_prior_weight, tau_prior_weight=0.0)

def residuals_with_zarc_priors(
    p,
    freqs,
    Z_exp,
    induct_used,
    num_cap,
    num_ind,
    zarc_prior_specs,
    n_prior_weight=1.0,
    tau_prior_weight=1.0,
    r_prior_weight=0.0
):
    base = residuals(p, freqs, Z_exp, induct_used, num_cap, num_ind)
    prior = zarc_prior_residuals(
        p,
        zarc_prior_specs,
        n_prior_weight=n_prior_weight,
        tau_prior_weight=tau_prior_weight,
        r_prior_weight=r_prior_weight
    )
    if prior.size == 0:
        return base
    return np.concatenate((base, prior))

def residuals_with_n_prior(
    p,
    freqs,
    Z_exp,
    induct_used,
    num_cap,
    num_ind,
    n_prior_specs,
    n_prior_weight=1.0
):
    base = residuals(p, freqs, Z_exp, induct_used, num_cap, num_ind)
    prior = n_prior_residuals(p, n_prior_specs, n_prior_weight=n_prior_weight)
    if prior.size == 0:
        return base
    return np.concatenate((base, prior))

def objective_func_de(p, freqs, Z_exp, induct_used, num_cap, num_ind):
    Z_model = calc_Z_model(p, freqs, induct_used, num_cap, num_ind)
    weight = np.sqrt(np.abs(Z_exp))
    err_re = (Z_model.real - Z_exp.real) / weight
    err_im = (Z_model.imag - Z_exp.imag) / weight
    return np.sum(err_re**2 + err_im**2)

def objective_func_de_with_n_prior(
    p,
    freqs,
    Z_exp,
    induct_used,
    num_cap,
    num_ind,
    n_prior_specs,
    n_prior_weight=1.0
):
    base_obj = objective_func_de(p, freqs, Z_exp, induct_used, num_cap, num_ind)
    prior = n_prior_residuals(p, n_prior_specs, n_prior_weight=n_prior_weight)
    return base_obj + float(np.sum(prior**2))

def objective_func_de_with_zarc_priors(
    p,
    freqs,
    Z_exp,
    induct_used,
    num_cap,
    num_ind,
    zarc_prior_specs,
    n_prior_weight=1.0,
    tau_prior_weight=1.0,
    r_prior_weight=0.0
):
    base_obj = objective_func_de(p, freqs, Z_exp, induct_used, num_cap, num_ind)
    prior = zarc_prior_residuals(
        p,
        zarc_prior_specs,
        n_prior_weight=n_prior_weight,
        tau_prior_weight=tau_prior_weight,
        r_prior_weight=r_prior_weight
    )
    return base_obj + float(np.sum(prior**2))

def estimate_eis_polarization_resistance(Z_exp, freqs=None):
    Z_exp = np.asarray(Z_exp, dtype=complex)
    z_re = Z_exp.real
    z_im = Z_exp.imag
    if freqs is None:
        freqs = np.arange(len(Z_exp), dtype=float)
    else:
        freqs = np.asarray(freqs, dtype=float)

    valid = np.isfinite(freqs) & np.isfinite(z_re) & np.isfinite(z_im)
    freqs = freqs[valid]
    z_re = z_re[valid]
    z_im = z_im[valid]
    if z_re.size < 3:
        return {
            'value': np.nan,
            'method': 'insufficient data',
            'r_high': np.nan,
            'r_low': np.nan,
            'num_intercepts': 0
        }

    order = np.argsort(freqs)[::-1]
    freqs = freqs[order]
    z_re = z_re[order]
    z_im = z_im[order]

    intercepts = []
    y_scale = float(np.nanpercentile(np.abs(z_im), 95))
    y_tol = max(1e-10, 1e-6 * y_scale)
    if abs(z_im[0]) <= y_tol and np.isfinite(z_re[0]) and np.isfinite(freqs[0]):
        intercepts.append((float(freqs[0]), float(z_re[0])))
    if abs(z_im[-1]) <= y_tol and np.isfinite(z_re[-1]) and np.isfinite(freqs[-1]):
        intercepts.append((float(freqs[-1]), float(z_re[-1])))

    for i in range(len(z_im) - 1):
        y0 = z_im[i]
        y1 = z_im[i + 1]
        x0 = z_re[i]
        x1 = z_re[i + 1]
        f0 = freqs[i]
        f1 = freqs[i + 1]

        if abs(y0) <= y_tol or abs(y1) <= y_tol:
            continue
        if y0 * y1 < 0 and abs(y1 - y0) > np.finfo(float).eps:
            frac = -y0 / (y1 - y0)
            x_cross = x0 + frac * (x1 - x0)
            if f0 > 0 and f1 > 0:
                f_cross = np.exp(np.log(f0) + frac * (np.log(f1) - np.log(f0)))
            else:
                f_cross = f0 + frac * (f1 - f0)
        else:
            continue

        if np.isfinite(x_cross) and np.isfinite(f_cross):
            intercepts.append((float(f_cross), float(x_cross)))

    # De-duplicate exact-zero points that can be seen in adjacent segments.
    deduped = []
    for f_cross, x_cross in intercepts:
        if not deduped or abs(np.log10(max(f_cross, np.finfo(float).tiny)) - np.log10(max(deduped[-1][0], np.finfo(float).tiny))) > 1e-6:
            deduped.append((f_cross, x_cross))
    intercepts = deduped

    if len(intercepts) >= 2:
        intercepts_sorted = sorted(intercepts, key=lambda item: item[0], reverse=True)
        r_high = intercepts_sorted[0][1]
        r_low = intercepts_sorted[-1][1]
        rpol = abs(r_low - r_high)
        if rpol > 0:
            return {
                'value': float(rpol),
                'method': "Z''=0 intercept interpolation",
                'r_high': float(r_high),
                'r_low': float(r_low),
                'num_intercepts': len(intercepts)
            }

    # Fallback for incomplete arcs; reported clearly so it is not mistaken for
    # the preferred PEMFC two-intercept constraint.
    finite_re = z_re[np.isfinite(z_re)]
    if finite_re.size < 3:
        fallback = np.nan
        r_high = np.nan
        r_low = np.nan
    else:
        r_high = float(np.nanpercentile(finite_re, 5))
        r_low = float(np.nanpercentile(finite_re, 95))
        fallback = max(0.0, r_low - r_high)
    return {
        'value': float(fallback) if np.isfinite(fallback) else np.nan,
        'method': 'P95-P5 fallback',
        'r_high': float(r_high) if np.isfinite(r_high) else np.nan,
        'r_low': float(r_low) if np.isfinite(r_low) else np.nan,
        'num_intercepts': len(intercepts)
    }
