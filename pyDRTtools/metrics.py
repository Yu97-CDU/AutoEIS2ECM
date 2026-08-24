# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import numpy as np

def calculate_error_metrics(Z_mod, Z_exp, num_params=None):
    """calculate RMSE and relative percentage error"""
    Z_mod = np.asarray(Z_mod, dtype=complex)
    Z_exp = np.asarray(Z_exp, dtype=complex)
    valid = (
        np.isfinite(Z_mod.real)
        & np.isfinite(Z_mod.imag)
        & np.isfinite(Z_exp.real)
        & np.isfinite(Z_exp.imag)
    )
    Z_mod = Z_mod[valid]
    Z_exp = Z_exp[valid]
    N = len(Z_exp)
    if N == 0:
        return {
            'rmse': np.nan, 'mae': np.nan, 'nrmse': np.nan, 'wrmse': np.nan,
            'chi_square': np.nan, 'rmse_re': np.nan, 'rmse_im': np.nan,
            'mae_re': np.nan, 'mae_im': np.nan, 'mean_err_re': np.nan,
            'mean_err_im': np.nan, 'max_err_re': np.nan, 'max_err_im': np.nan,
            'median_abs_residual': np.nan, 'p95_abs_residual': np.nan,
            'max_abs_residual': np.nan, 'chi_square_reduced': np.nan,
            'aic': np.nan, 'bic': np.nan,
            'err_re_array': np.full(valid.shape, np.nan),
            'err_im_array': np.full(valid.shape, np.nan)
        }

    residual = Z_mod - Z_exp
    rss_complex = np.sum(np.abs(residual)**2)
    rmse = np.sqrt(rss_complex / N)
    mae = np.mean(np.abs(residual))
    abs_Z = np.abs(Z_exp)
    safe_abs_Z = np.where(abs_Z > np.finfo(float).eps, abs_Z, np.finfo(float).eps)
    err_re_pct = (Z_mod.real - Z_exp.real) / safe_abs_Z * 100
    err_im_pct = (Z_mod.imag - Z_exp.imag) / safe_abs_Z * 100
    abs_residual_pct = np.sqrt(err_re_pct**2 + err_im_pct**2)

    z_range = np.max(abs_Z) - np.min(abs_Z)
    nrmse = rmse / z_range if z_range > np.finfo(float).eps else np.nan
    wrmse = np.sqrt(np.mean((np.abs(residual) / safe_abs_Z)**2))
    chi_square = np.sum((np.abs(residual) / safe_abs_Z)**2)
    dof = max(1, 2 * N - (num_params if num_params is not None else 0))
    chi_square_reduced = chi_square / dof

    aic = np.nan
    bic = np.nan
    if num_params is not None:
        n_obs = 2 * N
        rss_components = np.sum(residual.real**2 + residual.imag**2)
        if n_obs > 0 and rss_components > 0:
            aic = 2 * num_params + n_obs * np.log(rss_components / n_obs)
            bic = num_params * np.log(n_obs) + n_obs * np.log(rss_components / n_obs)

    err_re_full = np.full(valid.shape, np.nan)
    err_im_full = np.full(valid.shape, np.nan)
    err_re_full[valid] = err_re_pct
    err_im_full[valid] = err_im_pct
    
    metrics = {
        'rmse': rmse,
        'mae': mae,
        'nrmse': nrmse,
        'wrmse': wrmse,
        'chi_square': chi_square,
        'chi_square_reduced': chi_square_reduced,
        'rmse_re': np.sqrt(np.mean(residual.real**2)),
        'rmse_im': np.sqrt(np.mean(residual.imag**2)),
        'mae_re': np.mean(np.abs(residual.real)),
        'mae_im': np.mean(np.abs(residual.imag)),
        'mean_err_re': np.mean(np.abs(err_re_pct)),
        'mean_err_im': np.mean(np.abs(err_im_pct)),
        'max_err_re': np.max(np.abs(err_re_pct)),
        'max_err_im': np.max(np.abs(err_im_pct)),
        'median_abs_residual': np.median(abs_residual_pct),
        'p95_abs_residual': np.percentile(abs_residual_pct, 95),
        'max_abs_residual': np.max(abs_residual_pct),
        'aic': aic,
        'bic': bic,
        'err_re_array': err_re_full,
        'err_im_array': err_im_full
    }
    return metrics

def summarize_metrics(metrics, prefix=""):
    return (
        f"{prefix}RMSE          = {metrics['rmse']:.4e} Ohm.cm2\n"
        f"{prefix}MAE           = {metrics['mae']:.4e} Ohm.cm2\n"
        f"{prefix}WRMSE         = {metrics['wrmse']:.4e}\n"
        f"{prefix}NRMSE         = {metrics['nrmse']:.4e}\n"
        f"{prefix}Chi-square    = {metrics['chi_square']:.4e}\n"
        f"{prefix}Reduced chi2  = {metrics['chi_square_reduced']:.4e}\n"
        f"{prefix}Mean Err Z'   = {metrics['mean_err_re']:.3f}%\n"
        f"{prefix}Mean Err Z''  = {metrics['mean_err_im']:.3f}%\n"
        f"{prefix}Max |Resid|   = {metrics['max_abs_residual']:.3f}%\n"
        f"{prefix}P95 |Resid|   = {metrics['p95_abs_residual']:.3f}%\n"
    )
