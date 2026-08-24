# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import numpy as np
from scipy.signal import find_peaks
from scipy.integrate import simpson

def include_boundary_peaks(gamma_sub, peaks, prominence_threshold):
    """Add endpoint peaks that scipy.find_peaks cannot detect."""
    gamma_sub = np.asarray(gamma_sub, dtype=float)
    peaks = np.asarray(peaks, dtype=int)
    if gamma_sub.size < 3 or np.nanmax(gamma_sub) <= 0:
        return peaks

    edge_candidates = []
    max_gamma = float(np.nanmax(gamma_sub))
    edge_threshold = max(prominence_threshold, 0.25 * max_gamma)

    if gamma_sub[0] >= edge_threshold and gamma_sub[0] >= gamma_sub[1]:
        edge_candidates.append(0)
    if gamma_sub[-1] >= edge_threshold and gamma_sub[-1] >= gamma_sub[-2]:
        edge_candidates.append(len(gamma_sub) - 1)

    if not edge_candidates:
        return peaks
    return np.unique(np.concatenate([peaks, np.asarray(edge_candidates, dtype=int)]))

def get_peak_features(tau, gamma_sub, peaks, max_peaks):
    if len(peaks) == 0 or max_peaks == 0:
        return [], [], [], []
        
    peak_heights = gamma_sub[peaks]
    sorted_indices = np.argsort(peak_heights)[::-1][:max_peaks]
    kept_peaks = np.sort(peaks[sorted_indices]) 
    num_peaks = len(kept_peaks)
    
    minima_indices = [0]
    for i in range(num_peaks - 1):
        start_idx = kept_peaks[i]
        end_idx = kept_peaks[i+1]
        local_min_idx = start_idx + np.argmin(gamma_sub[start_idx:end_idx])
        minima_indices.append(local_min_idx)
    minima_indices.append(len(gamma_sub) - 1)
    
    Rp_list, n_list = [], []
    for i in range(num_peaks):
        start = minima_indices[i]
        end = minima_indices[i+1]
        gamma_segment = gamma_sub[start:end+1]
        Rp = simpson(gamma_segment, x=np.log(tau[start:end+1]))
        Rp_list.append(Rp)
        
        gamma_max = gamma_sub[kept_peaks[i]]
        if Rp > 0:
            n_val = (2 / np.pi) * np.arctan(2 * np.pi * (gamma_max / Rp))
        else:
            n_val = 1.0 
        n_list.append(n_val)
        
    return kept_peaks, Rp_list, n_list, minima_indices

def extract_extended_ecm_params(tau, gamma, R_ohm, L, prominence_threshold=0.01, max_ind_peaks=2):
    max_gamma_overall = np.max(np.abs(gamma))
    noise_floor = 1e-4 * max_gamma_overall if max_gamma_overall > 1e-8 else 1e-6
    
    gamma_cap = np.maximum(0, gamma)
    prom_cap = max(prominence_threshold * np.max(gamma_cap), noise_floor) if np.max(gamma_cap) > 0 else noise_floor
    peaks_cap, _ = find_peaks(gamma_cap, prominence=prom_cap, distance=3)
    peaks_cap_raw = peaks_cap.copy()
    peaks_cap = include_boundary_peaks(gamma_cap, peaks_cap, prom_cap)
    kept_cap, Rp_cap, n_cap, bounds_cap = get_peak_features(tau, gamma_cap, peaks_cap, max_peaks=7)
    
    if max_ind_peaks > 0:
        gamma_ind = np.maximum(0, -gamma) 
        prom_ind = max(prominence_threshold * np.max(gamma_ind), noise_floor) if np.max(gamma_ind) > 0 else noise_floor
        peaks_ind, _ = find_peaks(gamma_ind, prominence=prom_ind, distance=3)
        peaks_ind_raw = peaks_ind.copy()
        peaks_ind = include_boundary_peaks(gamma_ind, peaks_ind, prom_ind)
        kept_ind, Rp_ind, n_ind, bounds_ind = get_peak_features(tau, gamma_ind, peaks_ind, max_peaks=max_ind_peaks)
    else:
        kept_ind, Rp_ind, n_ind, bounds_ind = [], [], [], []
        peaks_ind_raw = []
        
    results = {
        'R_ohm': R_ohm, 'L': L,
        'num_cap': len(kept_cap), 'num_ind': len(kept_ind),
        'cap_peaks': kept_cap, 'ind_peaks': kept_ind,
        'cap_bounds': bounds_cap, 'ind_bounds': bounds_ind,
        'peak_criteria': {
            'user_prominence_fraction': prominence_threshold,
            'noise_floor': noise_floor,
            'max_abs_gamma': max_gamma_overall,
            'cap_prominence_threshold': prom_cap,
            'ind_prominence_threshold': prom_ind if max_ind_peaks > 0 else None,
            'distance_points': 3,
            'cap_candidates': len(peaks_cap),
            'ind_candidates': len(peaks_ind) if max_ind_peaks > 0 else 0,
            'cap_boundary_candidates': int(len(peaks_cap) - len(peaks_cap_raw)),
            'ind_boundary_candidates': int(len(peaks_ind) - len(peaks_ind_raw)) if max_ind_peaks > 0 else 0,
            'cap_kept_max': 7,
            'ind_kept_max': max_ind_peaks,
            'boundary_peak_rule': 'endpoints above prominence/edge threshold are included before integration'
        },
        'error': None
    }
    
    # fixed the error of empty array
    if len(kept_cap) == 0 and len(kept_ind) == 0:
        results['error'] = "No prominent peaks detected."
        return results

    for i, p_idx in enumerate(kept_cap):
        results[f'R_cap{i+1}'] = Rp_cap[i]
        results[f'n_cap{i+1}'] = n_cap[i]
        results[f'tau_cap{i+1}'] = tau[p_idx]
        
    for i, p_idx in enumerate(kept_ind):
        results[f'R_ind{i+1}'] = -Rp_ind[i] 
        results[f'n_ind{i+1}'] = n_ind[i]
        results[f'tau_ind{i+1}'] = tau[p_idx]
        
    return results

def summarize_peak_criteria(params):
    criteria = params.get('peak_criteria', {})
    if not criteria:
        return ""

    lines = [
        "========= Peak Detection Criteria =========",
        f"User prominence fraction = {criteria['user_prominence_fraction']:.3g}",
        f"Adaptive noise floor     = {criteria['noise_floor']:.3e}",
        f"Max |gamma|              = {criteria['max_abs_gamma']:.3e}",
        f"Cap prominence threshold = {criteria['cap_prominence_threshold']:.3e}",
    ]
    if criteria['ind_prominence_threshold'] is not None:
        lines.append(f"Ind prominence threshold = {criteria['ind_prominence_threshold']:.3e}")
    lines.extend([
        f"Min peak distance        = {criteria['distance_points']} grid points",
        f"Cap boundary candidates  = {criteria.get('cap_boundary_candidates', 0)}",
        f"Ind boundary candidates  = {criteria.get('ind_boundary_candidates', 0)}",
        f"Cap candidates kept      = {params['num_cap']} / {criteria['cap_candidates']} (max {criteria['cap_kept_max']})",
        f"Ind candidates kept      = {params['num_ind']} / {criteria['ind_candidates']} (max {criteria['ind_kept_max']})",
        f"Boundary peak rule       = {criteria.get('boundary_peak_rule', '')}",
        "Pseudo-peak filter       = prominence threshold + distance rule + boundary endpoints + top-ranked peak cap"
    ])
    return "\n".join(lines) + "\n"
