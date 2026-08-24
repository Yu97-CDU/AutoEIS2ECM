# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import numpy as np

try:
    from pyimpspec import DataSet, perform_kramers_kronig_test
except Exception:
    DataSet = None
    perform_kramers_kronig_test = None

try:
    from impedance.validation import linKK
except Exception:
    linKK = None

def validate_eis_with_kk(freqs, Z_exp):
    """Run a Kramers-Kronig validation and return plot-ready results."""
    freqs = np.asarray(freqs, dtype=float)
    Z_exp = np.asarray(Z_exp, dtype=complex)
    valid = (
        np.isfinite(freqs)
        & (freqs > 0)
        & np.isfinite(Z_exp.real)
        & np.isfinite(Z_exp.imag)
    )

    if np.count_nonzero(valid) < 6:
        raise ValueError("KK validation needs at least 6 finite positive-frequency data points.")

    f_valid = freqs[valid]
    Z_valid = Z_exp[valid]
    kk_error = None

    if DataSet is not None and perform_kramers_kronig_test is not None:
        try:
            dataset = DataSet(frequencies=f_valid, impedances=Z_valid, label="AutoEIS2ECM input")
            kk = perform_kramers_kronig_test(
                dataset,
                test='real',
                num_RC=0,
                add_capacitance=True,
                add_inductance=True,
                timeout=45,
                num_procs=1
            )
            Z_fit_valid = np.asarray(kk.get_impedances(), dtype=complex)
            _, res_re_pct, res_im_pct = kk.get_residuals_data()
            res_re_pct = np.asarray(res_re_pct, dtype=float)
            res_im_pct = np.asarray(res_im_pct, dtype=float)

            Z_fit = np.full(Z_exp.shape, np.nan + 1j * np.nan, dtype=complex)
            err_re = np.full(Z_exp.shape, np.nan, dtype=float)
            err_im = np.full(Z_exp.shape, np.nan, dtype=float)
            Z_fit[valid] = Z_fit_valid
            err_re[valid] = res_re_pct
            err_im[valid] = res_im_pct

            mean_re = float(np.nanmean(np.abs(err_re)))
            mean_im = float(np.nanmean(np.abs(err_im)))
            max_abs = float(np.nanmax(np.sqrt(err_re**2 + err_im**2)))
            rmse = float(np.sqrt(np.nanmean(np.abs(Z_fit - Z_exp)**2)))
            pseudo_chisqr = float(getattr(kk, 'pseudo_chisqr', np.nan))
            pass_estimate = (pseudo_chisqr < 1e-3) and (max(mean_re, mean_im) < 1.0)

            return {
                'method': 'pyimpspec Lin-KK',
                'passed': pass_estimate,
                'Z_fit': Z_fit,
                'err_re_array': err_re,
                'err_im_array': err_im,
                'rmse': rmse,
                'mean_err_re': mean_re,
                'mean_err_im': mean_im,
                'max_abs_residual': max_abs,
                'pseudo_chisqr': pseudo_chisqr,
                'estimated_noise_pct': float(kk.get_estimated_percent_noise()),
                'num_RC': int(kk.get_num_RC()),
                'log_F_ext': float(kk.get_log_F_ext()),
                'admittance': bool(kk.was_tested_on_admittance()),
                'warning': None
            }
        except Exception as exc:
            kk_error = exc

    if linKK is not None:
        try:
            try:
                from impedance.models.circuits.elements import circuit_elements
                circuit_elements.setdefault('np', np)
            except Exception:
                pass

            M, mu, Z_fit_valid, res_re, res_im = linKK(
                f_valid,
                Z_valid,
                c=0.85,
                max_M=50,
                fit_type='complex',
                add_cap=False
            )
            Z_fit_valid = np.asarray(Z_fit_valid, dtype=complex)
            res_re_pct = 100.0 * np.asarray(res_re, dtype=float)
            res_im_pct = 100.0 * np.asarray(res_im, dtype=float)

            Z_fit = np.full(Z_exp.shape, np.nan + 1j * np.nan, dtype=complex)
            err_re = np.full(Z_exp.shape, np.nan, dtype=float)
            err_im = np.full(Z_exp.shape, np.nan, dtype=float)
            Z_fit[valid] = Z_fit_valid
            err_re[valid] = res_re_pct
            err_im[valid] = res_im_pct

            mean_re = float(np.nanmean(np.abs(err_re)))
            mean_im = float(np.nanmean(np.abs(err_im)))
            max_abs = float(np.nanmax(np.sqrt(err_re**2 + err_im**2)))
            rmse = float(np.sqrt(np.nanmean(np.abs(Z_fit - Z_exp)**2)))
            pass_estimate = (mu < 0.85) and (max(mean_re, mean_im) < 1.0)

            return {
                'method': 'impedance.py Lin-KK',
                'passed': pass_estimate,
                'Z_fit': Z_fit,
                'err_re_array': err_re,
                'err_im_array': err_im,
                'rmse': rmse,
                'mean_err_re': mean_re,
                'mean_err_im': mean_im,
                'max_abs_residual': max_abs,
                'pseudo_chisqr': np.nan,
                'estimated_noise_pct': np.nan,
                'num_RC': int(M),
                'mu': float(mu),
                'log_F_ext': np.nan,
                'admittance': False,
                'warning': None
            }
        except Exception as exc:
            kk_error = exc if kk_error is None else kk_error

    raise RuntimeError(f"KK validation failed: {kk_error}")
