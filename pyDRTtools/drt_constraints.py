# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

"""Auditable sign constraints for conventional and extended DRT inversions.

The recommended fourth-quadrant mode preserves the stable v1.2 coefficient
partition and adds the physically required low-frequency curve constraint:
RBF coefficients are non-negative before the selected boundary and
non-positive at/after it, while reconstructed ``gamma`` is explicitly
non-positive throughout the low-frequency support.
"""

import numpy as np


DRT_SIGN_CONVENTIONAL = "conventional"
DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE = "low_frequency_nonpositive"
# Backward-compatible name used by the first v1.3 draft.
DRT_SIGN_LOW_FREQUENCY_ALLOWED = DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE
DRT_SIGN_FREE = "free_signed"
DRT_BOUNDARY_AUTO = "auto"

DRT_SIGN_MODE_LABELS = {
    DRT_SIGN_CONVENTIONAL: "Conventional DRT (gamma >= 0)",
    DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE: "Fourth-Quadrant Strong Constraint",
    DRT_SIGN_FREE: "Free Signed E-DRT (Diagnostic)",
}

_SIGN_MODE_ALIASES = {
    DRT_SIGN_CONVENTIONAL: DRT_SIGN_CONVENTIONAL,
    "nonnegative": DRT_SIGN_CONVENTIONAL,
    "positive": DRT_SIGN_CONVENTIONAL,
    DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE: DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    "fourth_quadrant": DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    "fourth-quadrant strong constraint": DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    "low_frequency_negative_constrained": DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    "low_frequency_negative_allowed": DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    "low_frequency_free": DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    "low-frequency negative allowed": DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE,
    DRT_SIGN_FREE: DRT_SIGN_FREE,
    "signed": DRT_SIGN_FREE,
    "free": DRT_SIGN_FREE,
}


def normalize_drt_sign_mode(sign_mode):
    """Return the canonical sign-mode identifier or raise a clear error."""
    if sign_mode is None:
        return DRT_SIGN_CONVENTIONAL
    key = str(sign_mode).strip().lower()
    try:
        return _SIGN_MODE_ALIASES[key]
    except KeyError as exc:
        valid = ", ".join(DRT_SIGN_MODE_LABELS)
        raise ValueError(f"Unknown DRT sign mode {sign_mode!r}; expected one of: {valid}") from exc


def is_auto_drt_boundary(value):
    """Return whether a fourth-quadrant boundary request means automatic."""
    if value is None:
        return True
    return str(value).strip().lower() in {"", "auto", "automatic"}


def estimate_fourth_quadrant_boundary(
    freq,
    z_imag,
    min_terminal_points=2,
    zero_tolerance=None,
):
    """Estimate the low-frequency signed-DRT boundary from ``Im(Z)=0``.

    The impedance convention in this project is ``Z = Z' + j Z''`` and the
    Nyquist ordinate is ``-Z''``.  Fourth-quadrant data therefore have
    ``Z'' > 0``.  Only the *terminal, lowest-frequency* positive-imaginary
    segment is used; a separate high-frequency inductive segment is ignored.

    The zero crossing is interpolated in log-frequency and converted with the
    DRT kernel relation ``omega * tau = 1``, i.e. ``tau = 1/(2*pi*f)``.
    """
    freq = np.asarray(freq, dtype=float).reshape(-1)
    z_imag = np.asarray(z_imag, dtype=float).reshape(-1)
    min_terminal_points = int(min_terminal_points)

    if freq.size != z_imag.size or freq.size < 2:
        raise ValueError("freq and z_imag must have the same length and at least two points")
    if np.any(~np.isfinite(freq)) or np.any(freq <= 0):
        raise ValueError("freq must contain only finite positive values")
    if np.any(~np.isfinite(z_imag)):
        raise ValueError("z_imag must contain only finite values")
    if min_terminal_points < 1:
        raise ValueError("min_terminal_points must be at least one")

    order = np.argsort(freq)[::-1]
    freq_desc = freq[order]
    imag_desc = z_imag[order]
    imag_scale = float(np.max(np.abs(imag_desc)))
    if zero_tolerance is None:
        zero_tolerance = max(1e-12, 100.0 * np.finfo(float).eps * max(1.0, imag_scale))
    zero_tolerance = float(zero_tolerance)
    if not np.isfinite(zero_tolerance) or zero_tolerance < 0:
        raise ValueError("zero_tolerance must be finite and non-negative")

    # Require a resolved fourth-quadrant segment at the low-frequency end.
    terminal_positive = 0
    for value in imag_desc[::-1]:
        if value > zero_tolerance:
            terminal_positive += 1
        else:
            break
    if terminal_positive < min_terminal_points:
        raise ValueError(
            "Automatic fourth-quadrant boundary requires at least "
            f"{min_terminal_points} consecutive lowest-frequency points with Im(Z) > 0; "
            f"found {terminal_positive}. Use Conventional DRT or enter a manual tau boundary."
        )

    positive_index = freq_desc.size - terminal_positive
    negative_candidates = np.flatnonzero(imag_desc[:positive_index] < -zero_tolerance)
    if negative_candidates.size == 0:
        raise ValueError(
            "Automatic fourth-quadrant boundary could not find a resolved Im(Z) < 0 point "
            "before the terminal low-frequency Im(Z) > 0 segment."
        )
    negative_index = int(negative_candidates[-1])

    # Neutral samples may lie between the last negative and first positive
    # point.  Bracketing the resolved signs makes the result deterministic and
    # robust to a measured point that is numerically close to zero.
    positive_candidates = np.flatnonzero(
        imag_desc[negative_index + 1:] > zero_tolerance
    )
    positive_index = negative_index + 1 + int(positive_candidates[0])

    f_negative = float(freq_desc[negative_index])
    f_positive = float(freq_desc[positive_index])
    z_negative = float(imag_desc[negative_index])
    z_positive = float(imag_desc[positive_index])
    interpolation_fraction = -z_negative / (z_positive - z_negative)
    log_cross = (
        np.log(f_negative)
        + interpolation_fraction * (np.log(f_positive) - np.log(f_negative))
    )
    crossover_frequency = float(np.exp(log_cross))
    negative_tau_start = float(1.0 / (2.0 * np.pi * crossover_frequency))

    return {
        "boundary_source": "auto_low_frequency_imaginary_crossover",
        "boundary_requested": DRT_BOUNDARY_AUTO,
        "negative_tau_start": negative_tau_start,
        "crossover_frequency_hz": crossover_frequency,
        "crossover_imaginary_sign_convention": "fourth quadrant: Im(Z) > 0; Nyquist ordinate = -Im(Z)",
        "boundary_conversion": "tau = 1 / (2*pi*f_crossover)",
        "terminal_fourth_quadrant_point_count": int(terminal_positive),
        "imaginary_zero_tolerance": zero_tolerance,
        "crossover_bracket_high_frequency_hz": f_negative,
        "crossover_bracket_low_frequency_hz": f_positive,
    }


def build_drt_inequality_constraints(
    num_series_terms,
    tau_vec,
    sign_mode=DRT_SIGN_CONVENTIONAL,
    negative_tau_start=1.0,
    gamma_mapping=None,
    gamma_tau_vec=None,
):
    """Build the ``G x <= h`` constraints for a DRT quadratic program.

    Fourth-quadrant mode uses an asymmetric but physically targeted rule:

    - coefficient centers with ``tau < cutoff`` satisfy ``x_i >= 0``;
    - coefficient centers with ``tau >= cutoff`` satisfy ``x_i <= 0``;
    - reconstructed ``gamma(tau) <= 0`` is enforced for ``tau >= cutoff``.

    No additional pointwise constraint is imposed on reconstructed gamma before
    the boundary.  The coefficient partition prevents independent negative
    mid/high-frequency modes, while allowing the smooth tail of a legitimate
    low-frequency RBF.  This avoids the over-constrained zero-width sign switch
    that degraded the first v1.3 implementation.
    """
    num_series_terms = int(num_series_terms)
    if num_series_terms < 0:
        raise ValueError("num_series_terms must be non-negative")

    tau_vec = np.asarray(tau_vec, dtype=float).reshape(-1)
    if np.any(~np.isfinite(tau_vec)) or np.any(tau_vec <= 0):
        raise ValueError("tau_vec must contain only finite positive values")

    sign_mode = normalize_drt_sign_mode(sign_mode)
    negative_tau_start = float(negative_tau_start)
    if not np.isfinite(negative_tau_start) or negative_tau_start <= 0:
        raise ValueError("negative_tau_start must be finite and greater than zero")

    if sign_mode == DRT_SIGN_CONVENTIONAL:
        nonnegative_drt = np.arange(tau_vec.size, dtype=int)
        nonpositive_drt = np.asarray([], dtype=int)
    elif sign_mode == DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE:
        nonnegative_drt = np.flatnonzero(tau_vec < negative_tau_start)
        nonpositive_drt = np.flatnonzero(tau_vec >= negative_tau_start)
    else:
        nonnegative_drt = np.asarray([], dtype=int)
        nonpositive_drt = np.asarray([], dtype=int)

    nonpositive_gamma_rows = np.asarray([], dtype=int)
    if gamma_mapping is not None or gamma_tau_vec is not None:
        if gamma_mapping is None or gamma_tau_vec is None:
            raise ValueError("gamma_mapping and gamma_tau_vec must be provided together")
        gamma_mapping = np.asarray(gamma_mapping, dtype=float)
        gamma_tau_vec = np.asarray(gamma_tau_vec, dtype=float).reshape(-1)
        if gamma_mapping.shape != (gamma_tau_vec.size, tau_vec.size):
            raise ValueError("gamma_mapping shape must be (len(gamma_tau_vec), len(tau_vec))")
        if np.any(~np.isfinite(gamma_mapping)):
            raise ValueError("gamma_mapping must contain only finite values")
        if np.any(~np.isfinite(gamma_tau_vec)) or np.any(gamma_tau_vec <= 0):
            raise ValueError("gamma_tau_vec must contain only finite positive values")
        if sign_mode == DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE:
            nonpositive_gamma_rows = np.flatnonzero(gamma_tau_vec >= negative_tau_start)

    num_variables = num_series_terms + tau_vec.size
    num_rows = (
        num_series_terms
        + nonnegative_drt.size
        + nonpositive_drt.size
        + nonpositive_gamma_rows.size
    )
    G = np.zeros((num_rows, num_variables), dtype=float)

    row = 0
    for variable_index in range(num_series_terms):
        G[row, variable_index] = -1.0  # series R/L >= 0
        row += 1
    for drt_index in nonnegative_drt:
        G[row, num_series_terms + drt_index] = -1.0  # coefficient >= 0
        row += 1
    for drt_index in nonpositive_drt:
        G[row, num_series_terms + drt_index] = 1.0  # coefficient <= 0
        row += 1
    for gamma_row in nonpositive_gamma_rows:
        G[row, num_series_terms:] = gamma_mapping[gamma_row, :]  # gamma <= 0
        row += 1

    h = np.zeros(num_rows, dtype=float)
    signed_count = tau_vec.size - nonnegative_drt.size - nonpositive_drt.size
    metadata = {
        "sign_mode": sign_mode,
        "sign_mode_label": DRT_SIGN_MODE_LABELS[sign_mode],
        "negative_tau_start": negative_tau_start,
        "series_nonnegative_count": num_series_terms,
        "drt_nonnegative_count": int(nonnegative_drt.size),
        "drt_nonpositive_count": int(nonpositive_drt.size),
        "drt_signed_count": int(signed_count),
        "drt_total_count": int(tau_vec.size),
        "gamma_nonnegative_guard_count": 0,
        "gamma_nonpositive_guard_count": int(nonpositive_gamma_rows.size),
        "rule": (
            "all DRT coefficients and reconstructed gamma constrained >= 0"
            if sign_mode == DRT_SIGN_CONVENTIONAL
            else "all DRT coefficients free signed"
            if sign_mode == DRT_SIGN_FREE
            else (
                f"RBF coefficients >= 0 for tau < {negative_tau_start:g} s; "
                f"RBF coefficients and reconstructed gamma <= 0 for tau >= {negative_tau_start:g} s"
            )
        ),
    }
    return G, h, metadata
