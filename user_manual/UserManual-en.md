# AutoEIS2ECM User Manual

## Notice

The software and this manual are copyrighted by the authors. This manual describes the AutoEIS2ECM `v1.3` interface, portable Windows release, and source-code workflow.

## 1. Software Overview

**AutoEIS2ECM** is a DRT-assisted equivalent circuit model (ECM) identification tool for electrochemical impedance spectroscopy (EIS). The current version is not limited to fitting a single EIS curve. It combines EIS fitting, DRT peak extraction, ZARC prior constraints, and post-fit ECM-DRT decomposition so that the identified ECM remains consistent with both the impedance spectrum and the DRT peak structure.

The current version supports:

- Importing `.csv` and `.txt` EIS files.
- Kramers-Kronig (KK / Lin-KK) validation.
- Manual exclusion and restoration of abnormal EIS data points.
- Conventional non-negative DRT, fourth-quadrant strong-constraint DRT, and free-signed diagnostic E-DRT reconstruction using Tikhonov regularization.
- Automatic detection of the terminal low-frequency fourth-quadrant boundary.
- Automatic regularization selection by GCV, mGCV, rGCV, LC, or user-defined `lambda`.
- Automatic capacitive and low-frequency inductive peak detection.
- Extraction of peak area, characteristic time constant, and ZARC shape factor.
- `lambda` sensitivity analysis for dominant DRT peaks.
- Automatic ECM assembly with `R_ohm`, optional high-frequency inductance `L_hf`, capacitive ZARC branches, and inductive ZARC-like branches.
- CNLS and Differential Evolution (DE) fitting.
- DRT-constrained fitting modes: EIS-only, DRT `n/tau` constrained, and DRT `n/tau` plus weak `R`-area preservation.
- ECM-DRT decomposition to compare fitted ZARC elements with the EIS-DRT spectrum.
- ECM parameter repeatability tests with configurable initial-value distributions, two robustness modes, and a matched EIS-only comparison.
- Comprehensive CSV export including parameters, constraints, KK metrics, fit diagnostics, excluded points, EIS residuals, DRT curves, and ECM-DRT components.

Typical application targets include fuel cells, lithium-ion batteries, electrolyzers, supercapacitors, and other electrochemical systems with multi-time-scale impedance responses.

## 2. Installation and Startup

The Windows release is provided as `AutoEIS2ECM_v1.3_portable.zip`. Extract the complete archive to a writable local directory, open the `AutoEIS2ECM` folder, and run `AutoEIS2ECM.exe`. Python does not need to be installed on the target computer.

<p align="center">
  <img src="fig_1.png" alt="Fig. 1 Software folder" />
</p>
<p align="center">Fig. 1 Software folder</p>

Note: `AutoEIS2ECM.exe` must remain in the same directory as the `_internal` folder. Do not run the executable from inside the ZIP archive. Because the executable is currently unsigned, Windows SmartScreen may ask for confirmation on first launch.

## 3. Input Data Format

The input file should be a header-free three-column `.csv` or `.txt` file:

```text
frequency_Hz, Z_real, Z_imag
```

Requirements:

- Column 1: frequency in Hz.
- Column 2: real part of impedance.
- Column 3: imaginary part of impedance.
- At least six finite positive-frequency data points are required for validation and downstream analysis.
- Excluded raw points are tracked and exported.

## 4. Interface Layout

<p align="center">
  <img src="fig_2.png" alt="Fig. 2 Main interface" width="80%" />
</p>
<p align="center">Fig. 2 AutoEIS2ECM v1.3 main interface before data import</p>

The main window contains three functional areas:

- **Configuration**: data import, settings, KK validation, DRT reconstruction, ECM fitting, and export.
- **Visualization**: Nyquist plots, KK residuals, E-DRT spectra, detected peaks, and ECM-DRT decomposition.
- **Dashboard**: text reports, error metrics, parameter diagnostics, and the automatically drawn ECM diagram.

## 5. Recommended Workflow

### 5.1 Import EIS Data

Click `1. Import EIS Data (.csv/.txt)` and select the input file. After import, the software displays the file name, frequency range, and raw Nyquist plot. The banner above the plots retains the input basename through subsequent KK, DRT, and ECM redraws.

Use `Clear All` to reset the current session.

### 5.2 Configure DRT and ECM Settings

- `Inductance`
  Select whether to include high-frequency parasitic inductance. Use `Include High-Freq L` when the high-frequency region shows inductive behavior from cables, fixtures, or device structure.

- `Reg Method` and `Custom lambda`
  Select the DRT regularization strategy. `GCV`, `mGCV`, `rGCV`, and `LC` are automatic methods. `Custom` uses the manually entered `lambda` value.

- `Fit Method`
  `CNLS (Fast, for Pure Capacitive)` is recommended for routine capacitive spectra.
  `DE (Global, for Inductive Data)` performs a global Differential Evolution search and is recommended for low-frequency inductive arcs or difficult spectra.

- `DRT Constraint`
  This toolbar is the main connection between DRT inversion and ECM fitting. It does not replace EIS fitting. Instead, it adds DRT-derived peak-position, peak-width, peak-area, and ZARC-shape information to the ECM optimization so that the final model is not driven only by the Nyquist residual.

  Available modes are:

  - `DRT n/tau + weak R area`
    Recommended default mode. The fitting target includes EIS residuals, DRT-derived `n` and `tau` constraints, and a weak peak-area / resistance-contribution preservation term. This mode is usually appropriate for PEMFC spectra and other multi-time-constant systems because it balances Nyquist fitting quality and DRT peak-structure consistency.

  - `DRT n/tau constrained`
    Uses only DRT-derived ZARC exponent `n` and time constant `tau` constraints. The weak `R`-area preservation term is disabled. This mode is useful when peak position and peak width should be constrained, while branch resistances are allowed to adjust more freely during EIS fitting.

  - `EIS Only (Legacy)`
    Conventional EIS-only fitting mode. It does not use DRT peak constraints and minimizes only the complex impedance residual. It is mainly intended as a reference case. If EIS-only fitting gives a low residual but the ECM-DRT decomposition strongly deviates from the EIS-DRT spectrum, the fitted ECM may suffer from parameter degeneracy or weak physical interpretability.

- `Use DRT n bounds/prior`
  This checkbox indicates whether the DRT-based ZARC exponent constraint is active. In the current version it is controlled automatically by the selected `DRT Constraint` mode, so it is normally disabled for manual editing.

  When active, each ZARC exponent `n` is assigned hard bounds centered on the DRT-derived estimate and an additional soft-prior penalty. The purpose is to prevent ECM fitting from pushing `n` to artificial boundary values or using `n` changes to compensate for inconsistent resistance, time constant, or peak-area values.

- `n window`
  `n window` is the half-width of the hard bound for the ZARC exponent. The default value is `0.08`. For example, if the DRT-derived value is `n_DRT = 0.90`, the fitted value is usually restricted to approximately `0.82-0.98`, subject also to the global physical bounds.

  A smaller `n window` forces the ECM element to follow the DRT-inferred peak width more closely and is suitable for clear, low-noise DRT peaks. A larger window gives EIS fitting more freedom and is more appropriate for overlapped peaks, unstable DRT inversion, or incomplete boundary peaks. If exported diagnostics repeatedly report `near lower bound` or `near upper bound`, check the peak assignment and consider increasing this window.

- `n weight`
  `n weight` is the soft-prior penalty weight for the ZARC exponent. The default value is `0.05`. The hard bound defines the allowed interval, while the soft prior controls whether the fitted value tends to remain close to `n_DRT` inside that interval. A larger value preserves DRT peak-width information more strongly; a smaller value gives the EIS residual more influence.

  If the ECM-DRT component is much narrower or broader than the corresponding EIS-DRT peak, increase `n weight`. If the EIS residual becomes noticeably worse, or if the DRT-derived `n` is unreliable for a specific peak, reduce this weight.

- `Use DRT tau bounds/prior`
  This checkbox indicates whether the DRT-based time-constant constraint is active. As with the `n` constraint, it is controlled automatically by the selected `DRT Constraint` mode.

  When active, each ZARC time constant `tau` is bounded around the DRT peak position in log10 space and receives an additional soft prior. This prevents one ECM element from drifting toward a neighboring DRT peak, which is especially important for overlapped peaks, low-frequency inductive arcs, and weak high-frequency peaks.

- `tau win`
  `tau win` is the time-constant constraint window in log10 decades. The default value is `0.50`, meaning that the fitted time constant may vary by approximately `10^0.5 = 3.16` times above or below the DRT peak location. For example, when `tau_DRT = 1 s`, the default hard interval is approximately `0.316-3.16 s`.

  A smaller `tau win` keeps the ECM element close to the DRT peak position. A larger window allows broader frequency adjustment and is useful when low-frequency data are incomplete, the DRT peak position is noise-sensitive, or the peak has a long tail. The software clips this value to a reasonable range if the input is too small or too large.

- `tau wt`
  `tau wt` is the soft-prior weight for the time constant. The default value is `0.01`. It penalizes the deviation of `log10(tau_ECM / tau_DRT)`, so the fitted element tends to remain near the DRT peak position even inside the hard bounds.

  If the ECM-DRT decomposition shows a ZARC component shifted toward a neighboring peak, or if the low-frequency inductive branch has a dynamic response time that is inconsistent with the DRT tail, increase `tau wt` or reduce `tau win`. If EIS fitting becomes unstable or the residual increases significantly, reduce this weight or enlarge the window.

- `R wt`
  `R wt` is the weak preservation weight for DRT peak area / resistance contribution. The default value is `0.02`. It is active only in `DRT n/tau + weak R area` mode. This term does not fix `R` to the DRT area. Instead, it adds a weak penalty so that the resistance contribution of each fitted ZARC branch does not drift too far from the corresponding DRT peak area.

  This constraint addresses a common degeneracy: the ECM may fit the EIS curve well by redistributing `R`, `n`, and `tau` among several branches, while the individual ECM-DRT components no longer match the EIS-DRT peak areas. A moderate `R wt` improves DRT interpretability. If it is too large, the Nyquist fit may degrade; if it is too small, the ECM-DRT decomposition may again deviate from the DRT spectrum.

  For PEMFC data, start with the default mode and weights. Then inspect `ECM-DRT Decomposition`, `Rfit/Rdrt`, `tau_fit/tau_DRT`, and `n_fit-n_DRT`. If one peak has a clearly excessive or insufficient ECM-DRT area while the overall EIS fit is acceptable, adjust `R wt` gradually. Avoid very large one-step changes.

- `Fit Points`
  Select the number of points used in ECM fitting. `Use All Data` uses all included points. `Max 50 Points (Fast)` is the default accelerated mode. `Max 30 Points (Ultra Fast)` is useful for quick preview runs.

- `Peak Sensit`
  Controls DRT peak-detection sensitivity. Lower values detect smaller peaks but may increase numerical pseudo-peaks. The software also applies a minimum-distance rule, boundary-peak handling, and peak-count limits.

- `Max Ind. Peaks`
  Sets the maximum number of low-frequency inductive peaks from 0 to 2. Use 0 when negative DRT peaks should be ignored. PEMFC spectra with low-frequency inductive loops may use 1 or 2.

- `DRT Sign Mode`
  `Conventional DRT` enforces `gamma >= 0` over the complete support. `Fourth-Quadrant Strong Constraint` preserves the v1.2 coefficient partition and enforces reconstructed `gamma <= 0` at/after the boundary. `Free Signed E-DRT` allows both coefficient signs everywhere and is intended only for diagnostic stress tests.

- `Fourth-quadrant boundary (Auto/s)`
  Used only by the fourth-quadrant strong mode. The default `Auto` sorts the spectrum by decreasing frequency and uses only the contiguous terminal low-frequency segment containing at least two `Im(Z)>0` points; a separate high-frequency lead-inductance segment is ignored. It interpolates the low-frequency `Im(Z)=0` crossing in log-frequency and converts it using `tau_cut=1/(2*pi*f_cross)`. RBF center coefficients remain non-negative below `tau_cut` and non-positive at/above it, while reconstructed gamma is strictly non-positive at/above the boundary. Gamma is not pointwise constrained before the boundary so that the smooth tail of a legitimate low-frequency Gaussian RBF is retained. A positive tau value can still be entered for manual or legacy comparison; fixed `1 Hz`/`1 s` is no longer the default. Auto stops with a clear error if no resolved terminal fourth-quadrant segment exists.

### 5.3 Run KK Validation

Click `2. Run KK Validation`. The software first attempts pyimpspec Lin-KK validation and falls back to impedance.py `linKK` when needed.

The report includes:

- KK method.
- PASS-like or REVIEW status.
- Number of RC elements.
- KK RMSE.
- Mean residuals of real and imaginary parts.
- Maximum residual magnitude.
- Pseudo chi-square, estimated noise, and `log(F_ext)` when available.

`REVIEW` is a data-quality warning, not an automatic rejection.

### 5.4 Exclude or Restore Data Points

After KK validation, click `Edit Excluded Points` to enable point-exclusion mode. Click a Nyquist data point to remove it from downstream DRT and ECM calculations. Excluded points are marked in the plot and exported.

Notes:

- At least six included points are retained.
- Excluding points clears KK, DRT, and ECM results. Re-run the analysis afterward.
- `Restore Excluded Points` restores all raw points.
- Be cautious when excluding continuous low-frequency deviations because they may reflect real mass-transport, water-management, or non-stationary behavior.

### 5.5 Compute E-DRT and Extract Priors

Click `3. Compute E-DRT & Get Priors`. The software:

1. Runs DRT inversion using the selected `lambda` strategy and DRT sign mode.
2. Reconstructs the impedance response from E-DRT.
3. Detects capacitive peaks and optional low-frequency inductive peaks.
4. Integrates each peak area to estimate polarization resistance `R`.
5. Estimates ZARC shape factor `n` from peak height and peak area.
6. Records peak time constant `tau` and characteristic frequency.
7. Generates the initial ECM structure and parameters.

The report lists the sign mode, active support rule, coefficient counts, low-frequency reconstructed-gamma guard count, post-solve maximum positive violation, peak parameters, and E-DRT reconstruction metrics.

### 5.6 Run Lambda Sensitivity

After E-DRT reconstruction, click `3b. Lambda Sensitivity`. The software tests:

```text
0.01x, 0.1x, 1x, 10x, 100x
```

around the current `lambda`.

The report includes peak-count range, dominant-peak resistance stability `S_Rp`, dominant-peak time-constant stability `S_tau`, and per-factor RMSE / WRMSE metrics.

As a rule of thumb, `S_Rp < 0.2` and `S_tau < 0.2` decades indicate stable dominant peaks.

### 5.7 Run Exact ECM Fitting

Click `4. Run Exact ECM Fitting`. The software automatically assembles:

```text
Z = R_ohm + optional L_hf + sum(ZARC_Ci) + sum(ZARC_Ij)
```

The selected `DRT Constraint` mode controls the fitting target:

- `EIS Only (Legacy)` minimizes only the complex EIS residual.
- `DRT n/tau constrained` uses DRT-derived `n` and `tau` constraints.
- `DRT n/tau + weak R area` also preserves the DRT peak-area contribution with a weak prior.

The fitting uses a `soft_l1` loss to improve robustness. The output report includes:

- Assembled ECM equation.
- Active fitting target.
- `n/tau/R` constraint settings.
- EIS polarization-resistance reference.
- Fitted ZARC parameters.
- DRT-prior versus fitted-parameter diagnostics.
- ECM/EIS polarization-resistance ratio.
- RMSE, MAE, WRMSE, NRMSE, chi-square, AIC, and BIC.

Warnings such as `near lower bound`, `near upper bound`, `cap R suppressed`, or `ind R amplified` indicate possible parameter coupling, boundary sticking, or over-compensation.

### 5.8 View ECM-DRT Decomposition

After ECM fitting, click `Show ECM-DRT Decomposition`. The software computes the analytical DRT distribution of each fitted ZARC element and overlays:

- The original EIS-DRT spectrum.
- Individual ECM-DRT components.
- The summed ECM-DRT curve.

This view checks whether the final ECM is consistent with the DRT peak location, width, area, and positive/negative peak structure. Legend entries can be clicked to hide or show individual components.

### 5.9 Run the ECM Parameter Repeatability Test

The `5. Repeatability Test` button becomes available only after `4. Run Exact ECM Fitting` finishes successfully. It evaluates how strongly the identified ECM parameters depend on sampled starting values or DRT-derived prior centers. It does not represent experimental repeatability unless independent experimental spectra are analyzed separately.

The configuration dialog records the active fitting method and DRT constraint mode. Its run-level defaults are:

- `Runs = 200`.
- `Random seed = 42`, which makes the sampling reproducible.
- `Retries per failed run = 0`.
- `Matched EIS Only comparison` enabled by default when the main fit uses a DRT-constrained mode. This comparison uses the same sampled initial values and optimizer seeds for the selected method and the EIS-only baseline.

For a quick workflow check, reduce the run count before launching a full 200-run analysis. DE fitting and matched EIS-only comparison can substantially increase execution time.

Each parameter can be enabled or fixed and assigned one of four distributions: `Fixed`, `Uniform`, `Normal`, or `Log-uniform`. The standard DRT-centered defaults are `R` ±10%, `tau` ±0.10 log10 decade, and `n` ±0.02; `R_ohm` and `L` remain fixed by default. Use `Reset to DRT Defaults` to restore these settings and `Preview Initial Distributions` to inspect a 500-sample preview before fitting.

Two test modes answer different questions:

- `Initialization Robustness` is the default. It perturbs optimizer starting values `p0` while keeping the original DRT prior centers, soft priors, and bounds fixed. It tests whether one unchanged DRT interpretation converges to consistent ECM parameters.
- `DRT Prior Robustness` perturbs both the DRT prior centers and `p0`. It tests sensitivity to uncertainty in DRT peak area, position, and width. Do not interpret the two modes as the same uncertainty source.

Every run starts independently and never inherits the previous optimum. The progress dialog supports cancellation, and a failed run does not stop the batch. Like-signed branches are reordered by relaxation time before statistics are calculated. The results dialog reports the mean, median, standard deviation, coefficient of variation, 5th–95th percentile interval, bias from the main ECM fit, and a stability class, with histograms and box plots for individual parameters.

`Mean ± SD` describes algorithmic identification spread. The SD is neither the standard error of the mean nor experimental measurement uncertainty. For asymmetric distributions, interpret it together with `Median [P5, P95]` and CV.

The repeatability results also include ECM-DRT shape-consistency metrics. `Normalized full-curve error` is the normalized L2 error between the signed EIS-DRT and analytical ECM-DRT curves; capacitive and inductive shape errors treat the positive and negative regions separately; area errors compare resistance contributions; and dominant-tau shifts report peak-position differences in log10 decades. Values closer to zero indicate stronger consistency with the calculated DRT, but do not prove a unique physical mechanism.

Select `Export ZIP Package` in the results dialog to create one repeatability archive. It can contain:

- `repeatability_raw_runs.csv` for all selected-method runs.
- `repeatability_report.csv` for test metadata, initial-value settings, parameter summaries, and failure records.
- `repeatability_eis_only_raw_runs.csv` when the matched baseline is enabled.
- 300 dpi result figures and a `README.txt` containing the data filename, test mode, random seed, and success/failure counts.

Importing new data, changing included points, recomputing DRT, or rerunning ECM fitting invalidates the previous repeatability result.

### 5.10 Export Results

Click `6. Export Results (.csv)`. When running from source, the default path is `results/EIS_Fit_Full_Results.csv` beside the script. In the portable release, the default is `AutoEIS2ECM/_internal/results/EIS_Fit_Full_Results.csv`. The software creates the folder when required; use the save dialog to choose another writable location if preferred.

The CSV contains:

- **Section 1: ECM Parameters**
  `lambda`, regularization strategy, fitting target, DRT constraint settings, EIS and ECM polarization resistance, DRT priors, and fitted parameters.

- **Section 1.2: Peak Detection Criteria**
  Peak thresholds, adaptive noise floor, minimum peak distance, candidate count, boundary-peak rule, and pseudo-peak filter.

- **Section 1.3: ZARC N/TAU Constraints**
  DRT targets, hard bounds, fitted values, and deviations for constrained elements.

- **Section 1.4: ZARC Fit Diagnostics**
  `Rfit/Rdrt`, `tau_fit/tau_DRT`, `n_fit-n_DRT`, bound fractions, and warnings.

- **Section 1.5: Lambda Sensitivity**
  Exported only if `Lambda Sensitivity` was run.

- **Section 1.6: Error Metrics**
  KK, E-DRT, and ECM fitting metrics.

- **Section 1.7: Excluded Raw EIS Points**
  Original points and inclusion status.

- **Section 1.8: ECM-DRT Shape Consistency**
  Full signed-curve, capacitive, and inductive shape errors; peak-area errors; and dominant-peak time-constant shifts. This section is available after successful ECM fitting.

- **Section 1.9: ECM Repeatability Summary**
  Run counts, seed, test mode, matched-baseline status, parameter statistics, and optional EIS-only baseline summary. This section is exported only after a repeatability test has been completed.

- **Section 2: EIS Curves & Residuals**
  Experimental EIS, KK fit, E-DRT reconstruction, ECM fit, and residuals.

- **Section 3: DRT Curves**
  EIS-DRT, summed ECM-DRT, and individual ECM-DRT components.

## 6. Plot Interpretation

### 6.1 Nyquist Plot

The Nyquist plot may show:

- `Included`: raw EIS data used in analysis.
- `Excluded`: manually removed raw points.
- `KK Fit`: KK / Lin-KK fitted curve.
- `E-DRT Pre-fit`: impedance reconstructed from E-DRT.
- `ECM Exact Fit`: final ECM fit.

### 6.2 DRT Plot

The DRT plot may show:

- Black curve: EIS-DRT spectrum.
- Gray horizontal line: `gamma = 0`.
- Upper colored peaks: capacitive peaks `C1, C2, ...`.
- Lower colored peaks: inductive peaks `I1, I2, ...`.
- Dashed or dotted components: analytical DRT components of fitted ECM elements.
- Red summed curve: total ECM-DRT distribution.

### 6.3 ECM Diagram

The automatically drawn ECM may contain:

- Optional high-frequency inductance `L_hf`.
- Ohmic resistance `R_ohm`.
- Capacitive ZARC branches `R_i || Q_i`.
- Low-frequency inductive ZARC-like branches shown in red.

The inductive branch is a phenomenological branch for negative DRT peaks or fourth-quadrant impedance loops. It should be interpreted together with operating conditions, water management, mass transport, and non-stationary effects.

## 7. Interpretation Guidelines

- Check KK validation first. `REVIEW` indicates that the data quality should be inspected.
- If `lambda` sensitivity shows large changes in peak count or dominant peak location, interpret small peaks cautiously.
- If the ECM has low EIS error but the ECM-DRT decomposition does not match the EIS-DRT peak structure, review the DRT constraint mode, peak count, `n/tau` windows, and excluded points.
- If the `ECM/EIS Rpol ratio` deviates strongly from 1, the total capacitive ECM polarization resistance is inconsistent with the experimental high-to-low-frequency intercept estimate.
- Low-frequency inductive peaks should not be directly interpreted as literal inductor elements. Use a phenomenological low-frequency inductive or negative-impedance branch description.

## 8. Repository and Citation

Repository:

```text
https://github.com/Yu97-CDU/AutoEIS2ECM
```

Suggested citation:

```text
Yu Jiang, Lei Huang, Chuanyu Sun, et al. Automated Decoupling of Complex Electrochemical Impedance Spectra via an Extended Distribution of Relaxation Times for Physics-Informed Equivalent Circuit Modeling. Electrochimica Acta. (Preparing)
```

## 9. Current Limitations

- The ECM is automatically assembled from ZARC elements. Mechanistic interpretation still requires electrochemical knowledge and operating-condition context.
- DRT inversion remains sensitive to frequency range, noise level, and regularization.
- Low-frequency inductive branches are phenomenological and should not be assigned to a single mechanism without supporting evidence.
- Manual point exclusion changes downstream DRT and ECM results. Excluded points should be retained in exported results and reported when used in publications.
- Repeatability statistics quantify optimizer/prior sensitivity for one imported spectrum. They should not be reported as experimental reproducibility or measurement uncertainty without independent repeated measurements.
