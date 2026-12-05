# AutoEIS2ECM v1.3

AutoEIS2ECM is a desktop application for electrochemical impedance spectroscopy (EIS) validation, distribution-of-relaxation-times (DRT) reconstruction, and DRT-guided equivalent-circuit-model (ECM) identification.

The software combines the complex-impedance fitting objective with DRT-derived peak position, width, area, and sign information. Its purpose is to reduce parameter degeneracy and make the fitted ZARC model easier to audit against the calculated DRT spectrum.

> 中文说明：[用户手册（中文）](user_manual/UserManual-zh.md)
>
> English documentation: [User Manual](user_manual/UserManual-en.md)

![AutoEIS2ECM v1.3 main interface](user_manual/fig_2.png)

## Highlights

- Header-free three-column `.csv` and `.txt` EIS import.
- Kramers–Kronig / Lin-KK validation with `PASS-like` or `REVIEW` reporting.
- Manual exclusion and restoration of raw EIS points with an auditable inclusion record.
- Tikhonov DRT inversion with GCV, mGCV, rGCV, L-curve, or custom regularization.
- Conventional non-negative, fourth-quadrant strong-constraint, and free-signed diagnostic DRT modes.
- Automatic low-frequency fourth-quadrant boundary detection from the terminal `Im(Z) > 0` segment.
- Capacitive and low-frequency inductive DRT peak extraction.
- Automatic ZARC ECM assembly with optional high-frequency inductance.
- Fast CNLS and global Differential Evolution fitting.
- DRT-guided `n/tau` bounds and priors with optional weak resistance-area preservation.
- Lambda sensitivity, ECM-DRT decomposition, fit diagnostics, and shape-consistency metrics.
- Parameter repeatability testing with configurable distributions and a matched EIS-only baseline.
- Comprehensive CSV and repeatability ZIP export.

## Download and Run the Windows Release

Download `AutoEIS2ECM_v1.3_portable.zip` from the [v1.3 release page](https://github.com/Yu97-CDU/AutoEIS2ECM/releases/tag/v1.3).

1. Extract the complete ZIP archive to a writable local directory.
2. Open the extracted `AutoEIS2ECM` folder.
3. Double-click `AutoEIS2ECM.exe`.

Python is not required on the target computer. Keep `AutoEIS2ECM.exe` and the `_internal` folder together. Do not run the executable from inside the ZIP archive.

The executable is currently unsigned, so Windows SmartScreen may request confirmation on first launch.

## Run from Source

Python 3.10 is recommended. Using a dedicated Conda environment avoids conflicts with other scientific Python installations.

```powershell
conda create -n autoeis2ecm python=3.10 -y
conda activate autoeis2ecm
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python extend_GUI_hybrid.py
```

The principal source dependencies are PyQt5, NumPy, SciPy, Matplotlib, pandas, scikit-learn, CVXOPT, impedance.py, and pyimpspec. See [requirements.txt](requirements.txt) for the declared versions.

## Input Data

Input files must be header-free and contain three columns:

```text
frequency_Hz, Z_real, Z_imag
```

- Frequency must be finite and positive.
- Impedance values use the same units throughout one file; the GUI labels results as `Ohm.cm2`.
- The third column is `Im(Z)`. The Nyquist plot displays `-Im(Z)`.
- At least six valid points are required for validation and downstream analysis.

Example:

```text
10000,0.1024,-0.0018
7943.3,0.1026,-0.0021
6309.6,0.1029,-0.0025
```

## Example Datasets

Open-source example EIS datasets are provided in [`examples/`](examples/) for immediate testing:

| File | System Type | Points | Frequency Range | Suggested DRT Mode |
| :--- | :--- | :---: | :---: | :--- |
| [`Cambridge_state_V_25C01_C10.csv`](examples/Cambridge_state_V_25C01_C10.csv) | Lithium-ion battery (capacitive) | 60 | 20 kHz – 0.02 Hz | `Conventional DRT (gamma >= 0)` |
| [`LIB_data.csv`](examples/LIB_data.csv) | Lithium-ion battery (capacitive) | 107 | 1 kHz – 0.005 Hz | `Conventional DRT (gamma >= 0)` |
| [`FC1_EIS20A_postpola_T000.csv`](examples/FC1_EIS20A_postpola_T000.csv) | PEMFC at 20 A | 78 | 10 kHz – 0.05 Hz | `Fourth-Quadrant Strong Constraint` (`Auto`, 1 inductive peak) |
| [`FC1_EIS70A_postpola_T348.csv`](examples/FC1_EIS70A_postpola_T348.csv) | PEMFC at 70 A | 78 | 10 kHz – 0.05 Hz | `Fourth-Quadrant Strong Constraint` (`Auto`, 1 inductive peak) |
| [`FC1_EIS70A_postpola_T658.csv`](examples/FC1_EIS70A_postpola_T658.csv) | PEMFC at 70 A | 78 | 10 kHz – 0.05 Hz | `Fourth-Quadrant Strong Constraint` (`Auto`, 1 inductive peak) |

## Recommended Workflow

1. Select `1. Import EIS Data (.csv/.txt)`.
2. Run `2. Run KK Validation` and review the residual metrics.
3. If necessary, use `Edit Excluded Points`, then rerun validation.
4. Select `3. Compute E-DRT & Get Priors`.
5. Optionally run `3b. Lambda Sensitivity`.
6. Select `4. Run Exact ECM Fitting`.
7. Use `Show ECM-DRT Decomposition` to compare the EIS-DRT and analytical ECM-DRT curves.
8. Optionally run `5. Repeatability Test`.
9. Select `6. Export Results (.csv)`.

`Clear All` resets the active session. Importing new data, changing included points, recomputing DRT, or rerunning ECM fitting invalidates downstream results that depend on the previous state.

## Default v1.3 Settings

| Setting | Default |
|---|---|
| High-frequency inductance | `Include High-Freq L` |
| Regularization method | `GCV` |
| ECM fitting method | `CNLS (Fast, for Pure Capacitive)` |
| DRT-guided fitting target | `DRT n/tau + weak R area` |
| `n` bound half-width / prior weight | `0.08 / 0.05` |
| `tau` window / prior weight | `0.50 decade / 0.01` |
| Weak `R`-area prior weight | `0.02` |
| ECM fitting points | `Max 50 Points (Fast)` |
| Peak prominence | `0.05` |
| Maximum inductive peaks | `1` |
| DRT sign mode | `Fourth-Quadrant Strong Constraint` |
| Fourth-quadrant boundary | `Auto` |

For conventional spectra without a terminal fourth-quadrant segment, select `Conventional DRT (gamma >= 0)`. `Free Signed E-DRT (Diagnostic)` is intended for stress testing because unrestricted signed inversion can create cancellation artifacts.

## Fourth-Quadrant Strong Constraint

The recommended fourth-quadrant mode uses only the contiguous lowest-frequency `Im(Z) > 0` segment and ignores a separate high-frequency lead-inductance crossing. It interpolates the terminal `Im(Z) = 0` crossing in log-frequency and converts it using:

```text
tau_cut = 1 / (2*pi*f_cross)
```

RBF-center coefficients remain non-negative below `tau_cut` and non-positive at or above it. The reconstructed `gamma(tau)` is audited over the complete low-frequency support and must remain non-positive there within a scale-aware numerical tolerance. A positive manual boundary in seconds is available for reproducibility and legacy comparisons.

## ECM Fitting Modes

- `DRT n/tau + weak R area` applies DRT-centered `n` and `tau` bounds/priors plus a weak branch-resistance area prior.
- `DRT n/tau constrained` applies the `n` and `tau` constraints without resistance-area preservation.
- `EIS Only (Legacy)` minimizes the complex EIS residual without DRT parameter constraints and is useful as a baseline.

The assembled model is:

```text
Z = R_ohm + optional L_hf + sum(ZARC_Ci) + sum(ZARC_Ij)
```

CNLS uses bounded nonlinear least squares with a `soft_l1` loss. DE uses a global Differential Evolution search and is slower, but can be useful for inductive or difficult spectra.

## Repeatability Analysis

`5. Repeatability Test` is enabled after a successful ECM fit.

- Default run count: `200`.
- Default random seed: `42`.
- Default retries per failed run: `0`.
- Parameter distributions: `Fixed`, `Uniform`, `Normal`, and `Log-uniform`.
- Standard perturbations: `R` ±10%, `tau` ±0.10 log10 decade, and `n` ±0.02; `R_ohm` and `L` remain fixed by default.
- `Initialization Robustness` perturbs optimizer starting values while keeping DRT priors fixed.
- `DRT Prior Robustness` perturbs both prior centers and optimizer starting values.
- Matched EIS-only comparison reuses the same sampled initial values and optimizer seeds.

These statistics quantify algorithmic sensitivity for one imported spectrum. They are not experimental repeatability or measurement uncertainty unless independent repeated measurements are analyzed.

## Output

The main CSV can include:

- DRT sign and boundary metadata.
- DRT priors, fitted ECM parameters, active constraints, and branch diagnostics.
- Peak-detection criteria and lambda-sensitivity results.
- KK, DRT-reconstruction, and ECM-fit error metrics.
- Raw-point inclusion/exclusion records.
- ECM-DRT shape-consistency and repeatability summaries.
- Experimental, KK, DRT-reconstructed, and ECM-fitted impedance curves with residuals.
- EIS-DRT, summed ECM-DRT, and individual ECM component curves.

When running from source, the default path is `results/EIS_Fit_Full_Results.csv`. In the portable release, it is `AutoEIS2ECM/_internal/results/EIS_Fit_Full_Results.csv`. The save dialog can select another writable location.

The repeatability results dialog can export a ZIP containing raw runs, a combined report, optional matched EIS-only runs, 300 dpi figures, and a metadata README.

## Documentation

- [English User Manual](user_manual/UserManual-en.md)
- [中文用户手册](user_manual/UserManual-zh.md)

## Tests

Run the regression tests from the repository root:

```powershell
python -m unittest discover -s tests -v
```

The current tests cover DRT sign constraints, automatic fourth-quadrant boundary detection, ECM-DRT shape metrics, repeatability sampling, matched baselines, and export structure.

## Current Limitations

- The automatically assembled ECM uses ZARC elements and remains a phenomenological representation.
- Mechanistic interpretation requires operating-condition and electrochemical context.
- DRT results remain sensitive to frequency coverage, noise, and regularization.
- A low-frequency inductive/negative branch should not be assigned to a unique mechanism without independent evidence.
- Manual point exclusion changes all downstream DRT and ECM results and must be reported when used.

## Citation

If you use AutoEIS2ECM in your research, please cite:

> Jiang, Y., Huang, L., Sun, C., Liang, J., Song, P., Chen, G., & Xin, X. *Automated Decoupling of Complex Electrochemical Impedance Spectra via an Extended Distribution of Relaxation Times for Physics-Informed Equivalent Circuit Modeling*. (Manuscript under review)

```bibtex
@article{jiang2026autoeis2ecm,
  title   = {Automated Decoupling of Complex Electrochemical Impedance Spectra via an Extended Distribution of Relaxation Times for Physics-Informed Equivalent Circuit Modeling},
  author  = {Jiang, Yu and Huang, Lei and Sun, Chuanyu and Liang, Jianhong and Song, Pucha and Chen, Gang and Xin, Xiaojun},
  year    = {2026},
  note    = {Software available at https://github.com/Yu97-CDU/AutoEIS2ECM}
}
```

## Upstream Attribution

AutoEIS2ECM builds on and extends the open-source [pyDRTtools](https://github.com/ciuccislab/pyDRTtools) implementation (MIT License, Ciucci's Lab). The `pyDRTtools` directory contains upstream-derived discretization and regularization routines together with AutoEIS2ECM-specific constraint, validation, fitting, diagnostic, and repeatability modules. Please retain the applicable copyright and license notices when redistributing or modifying the software.

Foundational upstream references for the underlying DRT discretization and regularization routines:

- Wan, T. H., Saccoccio, M., Chen, C., & Ciucci, F. (2015). Influence of the discretization methods on the distribution of relaxation times deconvolution: implementing radial basis functions with DRTtools. *Electrochimica Acta*, 184, 483–499. https://doi.org/10.1016/j.electacta.2015.09.097
- Maradesa, A., Py, B., Wan, T. H., Effat, M. B., & Ciucci, F. (2023). Selecting the Regularization Parameter in the Distribution of Relaxation Times. *Journal of The Electrochemical Society*, 170, 030502. https://doi.org/10.1149/1945-7111/acbca4

## License and Support

The repository is distributed under the [MIT License](LICENSE).

For AutoEIS2ECM questions or bug reports, please open an issue on [GitHub Issues](https://github.com/Yu97-CDU/AutoEIS2ECM/issues) (including the software version, input-data format, selected settings, and complete error message) or contact Yu Jiang (`jiangyu@cdu.edu.cn`, Chengdu University).
