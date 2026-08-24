# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

import sys
import csv
import os
import tempfile
import numpy as np

import matplotlib
matplotlib.use('Qt5Agg')
import matplotlib.pyplot as plt

from PyQt5 import QtWidgets, QtCore, QtGui
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar

from pyDRTtools import runs
from pyDRTtools.ecm_fitting import fit_ecm_from_drt_priors, format_ecm_fit_report
from pyDRTtools.ecm_model import (
    build_ecm_drt_decomposition,
    calculate_drt_shape_metrics,
    format_drt_shape_report,
    get_zarc_component_records,
)
from pyDRTtools.kk_validation import validate_eis_with_kk
from pyDRTtools.lambda_analysis import describe_lambda_strategy, run_lambda_sensitivity
from pyDRTtools.metrics import calculate_error_metrics, summarize_metrics
from pyDRTtools.peak_extraction import extract_extended_ecm_params, summarize_peak_criteria
from pyDRTtools.repeatability_analysis import (
    create_repeatability_zip,
    default_parameter_settings,
    export_repeatability_results,
    run_repeatability,
)
from pyDRTtools.repeatability_gui import RepeatabilityConfigDialog, RepeatabilityResultsDialog

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial']
plt.rcParams['axes.unicode_minus'] = False  

# ================= main GUI class =================
class AdvancedDRTGUI(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("AutoEIS2ECM v1.3: Sign-Constrained DRT & Hybrid ECM Analyzer")
        self.resize(1200, 850) 
        self.eis_data = None
        self.current_data_filename = None
        self.extracted_params = None 
        self.cnls_params = None 
        self.kk_result = None
        self.lambda_sensitivity = None
        self.show_ecm_drt_decomp = False
        self.error_metrics_drt = None
        self.error_metrics_cnls = None
        self.cnls_valid_mask = None 
        self.drt_shape_metrics = None
        self.repeatability_result = None
        self.repeatability_results_dialog = None
        self.raw_freq = None
        self.raw_Z_prime = None
        self.raw_Z_double_prime = None
        self.data_include_mask = None
        self.exclude_points_mode = False
        self.ecm_drt_visibility = {}
        self._drt_legend_artists = {}
        self._running_depth = 0
        self.initUI()

    def initUI(self):
        central_widget = QtWidgets.QWidget()
        self.setCentralWidget(central_widget)
        main_layout = QtWidgets.QHBoxLayout(central_widget)
        main_layout.setContentsMargins(6, 6, 6, 6)
        main_layout.setSpacing(6)

        control_widget = QtWidgets.QWidget()
        control_panel = QtWidgets.QVBoxLayout(control_widget)
        control_panel.setContentsMargins(0, 0, 6, 0)
        control_panel.setSpacing(5)
        
        self.btn_import = QtWidgets.QPushButton("1. Import EIS Data (.csv/.txt)")
        self.btn_import.clicked.connect(self.import_data)
        self.btn_import.setMinimumHeight(34)

        self.btn_clear_all = QtWidgets.QPushButton("Clear All")
        self.btn_clear_all.clicked.connect(self.clear_all)
        self.btn_clear_all.setMinimumHeight(34)
        
        param_group = QtWidgets.QGroupBox("DRT & ECM Settings")
        param_layout = QtWidgets.QFormLayout()
        param_layout.setContentsMargins(6, 6, 6, 6)
        param_layout.setHorizontalSpacing(8)
        param_layout.setVerticalSpacing(3)
        param_layout.setFieldGrowthPolicy(QtWidgets.QFormLayout.AllNonFixedFieldsGrow)
        
        self.cb_induct = QtWidgets.QComboBox()
        self.cb_induct.addItems(["L = 0 (Exclude High-Freq L)", "Include High-Freq L"])
        self.cb_induct.setCurrentIndex(1)
        
        self.cb_reg = QtWidgets.QComboBox()
        self.cb_reg.addItems(["GCV", "mGCV", "rGCV", "LC", "Custom"])
        self.cb_reg.currentTextChanged.connect(self.toggle_lambda_input)
        
        self.line_lambda = QtWidgets.QLineEdit("1e-3")
        self.line_lambda.setEnabled(False) 
        self.line_lambda.setToolTip("select Custom to input manually; other modes will show the result of automatic optimization")
        
        # ----------------- insert: parameter identification method selection dropdown box -----------------
        self.cb_fit_method = QtWidgets.QComboBox()
        self.cb_fit_method.addItems(["CNLS (Fast, for Pure Capacitive)", "DE (Global, for Inductive Data)"])
        self.cb_fit_method.setToolTip("select CNLS for pure capacitive; select DE for inductive data")
        # -------------------------------------------------------------

        self.cb_drt_constraint = QtWidgets.QComboBox()
        self.cb_drt_constraint.addItems([
            "DRT n/tau + weak R area",
            "DRT n/tau constrained",
            "EIS Only (Legacy)"
        ])
        self.cb_drt_constraint.setCurrentText("DRT n/tau + weak R area")
        self.cb_drt_constraint.setToolTip("select EIS-only legacy or DRT-guided n/tau/R constraints")
        self.cb_drt_constraint.currentTextChanged.connect(self.update_fitting_mode_controls)

        self.chk_zarc_n_constraint = QtWidgets.QCheckBox("Use DRT n bounds/prior")
        self.chk_zarc_n_constraint.setChecked(True)
        self.chk_zarc_n_constraint.setToolTip("constrain each ZARC exponent n near the DRT-derived n value")

        self.line_n_window = QtWidgets.QLineEdit("0.08")
        self.line_n_window.setToolTip("half-width for hard n bounds around n_DRT, e.g. 0.08 means n_DRT +/- 0.08")

        self.line_n_prior_weight = QtWidgets.QLineEdit("0.05")
        self.line_n_prior_weight.setToolTip("soft penalty weight for (n_ECM - n_DRT) / n_window; use 0 for hard bounds only")

        self.chk_zarc_tau_constraint = QtWidgets.QCheckBox("Use DRT tau bounds/prior")
        self.chk_zarc_tau_constraint.setChecked(True)
        self.chk_zarc_tau_constraint.setToolTip("constrain each ZARC time constant tau near the DRT peak position")

        self.line_tau_window = QtWidgets.QLineEdit("0.50")
        self.line_tau_window.setToolTip("half-width for hard tau bounds in log10 decades; 0.50 means about x/divide by 3.16")

        self.line_tau_prior_weight = QtWidgets.QLineEdit("0.01")
        self.line_tau_prior_weight.setToolTip("soft penalty weight for log10(tau_ECM / tau_DRT) / tau_window; use 0 for hard bounds only")

        self.line_r_prior_weight = QtWidgets.QLineEdit("0.02")
        self.line_r_prior_weight.setToolTip("weak penalty weight for (R_ECM - R_DRT) / |R_DRT|; use 0 to disable R-area preservation")

        self.line_prominence = QtWidgets.QLineEdit("0.05")
        self.line_prominence.setToolTip("input prominence threshold (e.g., 0.05)")

        # ================= insert: downsampling acceleration option =================
        self.cb_downsample = QtWidgets.QComboBox()
        self.cb_downsample.addItems(["Use All Data", "Max 50 Points (Fast)", "Max 30 Points (Ultra Fast)"])
        self.cb_downsample.setCurrentIndex(1) # default to use 100 points for downsampling acceleration
        self.cb_downsample.setToolTip("select Custom to input manually; other modes will show the result of automatic optimization")
        # =======================================================
        
        self.spin_ind_peaks = QtWidgets.QSpinBox()
        self.spin_ind_peaks.setRange(0, 2)
        self.spin_ind_peaks.setValue(1)

        self.cb_drt_sign_mode = QtWidgets.QComboBox()
        for mode, label in runs.DRT_SIGN_MODE_LABELS.items():
            self.cb_drt_sign_mode.addItem(label, mode)
        self.cb_drt_sign_mode.setCurrentIndex(
            self.cb_drt_sign_mode.findData(runs.DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE)
        )
        self.cb_drt_sign_mode.setToolTip(
            "Recommended for terminal low-frequency fourth-quadrant EIS: "
            "non-negative high/mid-frequency RBF centers and gamma <= 0 in the detected low-frequency support."
        )

        self.line_negative_tau_start = QtWidgets.QLineEdit("Auto")
        self.line_negative_tau_start.setToolTip(
            "Auto: use only the terminal low-frequency Im(Z)>0 crossing; "
            "or enter a positive tau in seconds for legacy/manual comparison."
        )

        drt_constraint_group = QtWidgets.QGroupBox("DRT Constraint")
        drt_constraint_layout = QtWidgets.QGridLayout(drt_constraint_group)
        drt_constraint_layout.setContentsMargins(6, 6, 6, 6)
        drt_constraint_layout.setHorizontalSpacing(6)
        drt_constraint_layout.setVerticalSpacing(3)
        drt_constraint_layout.addWidget(self.cb_drt_constraint, 0, 0, 1, 4)
        drt_constraint_layout.addWidget(self.chk_zarc_n_constraint, 1, 0, 1, 2)
        drt_constraint_layout.addWidget(QtWidgets.QLabel("n window"), 1, 2)
        drt_constraint_layout.addWidget(self.line_n_window, 1, 3)
        drt_constraint_layout.addWidget(QtWidgets.QLabel("n weight"), 2, 0)
        drt_constraint_layout.addWidget(self.line_n_prior_weight, 2, 1)
        drt_constraint_layout.addWidget(self.chk_zarc_tau_constraint, 2, 2, 1, 2)
        drt_constraint_layout.addWidget(QtWidgets.QLabel("tau win"), 3, 0)
        drt_constraint_layout.addWidget(self.line_tau_window, 3, 1)
        drt_constraint_layout.addWidget(QtWidgets.QLabel("tau wt"), 3, 2)
        drt_constraint_layout.addWidget(self.line_tau_prior_weight, 3, 3)
        drt_constraint_layout.addWidget(QtWidgets.QLabel("R wt"), 4, 0)
        drt_constraint_layout.addWidget(self.line_r_prior_weight, 4, 1)
        
        param_layout.addRow("Inductance:", self.cb_induct)
        param_layout.addRow("Reg Method:", self.cb_reg)
        param_layout.addRow("Custom \u03BB:", self.line_lambda)
        param_layout.addRow("Fit Method:", self.cb_fit_method)
        param_layout.addRow(drt_constraint_group)
        param_layout.addRow("Fit Points:", self.cb_downsample)
        param_layout.addRow("Peak Sensit:", self.line_prominence)
        param_layout.addRow("Max Ind. Peaks:", self.spin_ind_peaks)
        param_layout.addRow("DRT Sign Mode:", self.cb_drt_sign_mode)
        param_layout.addRow("Fourth-quadrant boundary (Auto/s):", self.line_negative_tau_start)
        param_group.setLayout(param_layout)
        
        self.btn_run_kk = QtWidgets.QPushButton("2. Run KK Validation")
        self.btn_run_kk.clicked.connect(self.run_kk_validation_gui)
        self.btn_run_kk.setMinimumHeight(34)
        self.btn_run_kk.setEnabled(False)

        self.btn_exclude_points = QtWidgets.QPushButton("Edit Excluded Points")
        self.btn_exclude_points.setCheckable(True)
        self.btn_exclude_points.clicked.connect(self.toggle_exclude_points_mode)
        self.btn_exclude_points.setMinimumHeight(34)
        self.btn_exclude_points.setEnabled(False)

        self.btn_restore_points = QtWidgets.QPushButton("Restore Excluded Points")
        self.btn_restore_points.clicked.connect(self.restore_excluded_points)
        self.btn_restore_points.setMinimumHeight(34)
        self.btn_restore_points.setEnabled(False)

        self.btn_run_drt = QtWidgets.QPushButton("3. Compute E-DRT & Get Priors")
        self.btn_run_drt.clicked.connect(self.run_drt_analysis)
        self.btn_run_drt.setMinimumHeight(34)
        self.btn_run_drt.setEnabled(False)

        self.btn_lambda_sens = QtWidgets.QPushButton("3b. Lambda Sensitivity")
        self.btn_lambda_sens.clicked.connect(self.run_lambda_sensitivity_gui)
        self.btn_lambda_sens.setMinimumHeight(34)
        self.btn_lambda_sens.setEnabled(False)

        self.btn_run_cnls = QtWidgets.QPushButton("4. Run Exact ECM Fitting")
        self.btn_run_cnls.clicked.connect(self.run_cnls_fitting)
        self.btn_run_cnls.setMinimumHeight(34)
        self.btn_run_cnls.setStyleSheet("background-color: #d4edda;")
        self.btn_run_cnls.setEnabled(False)

        self.btn_ecm_drt = QtWidgets.QPushButton("Show ECM-DRT Decomposition")
        self.btn_ecm_drt.setCheckable(True)
        self.btn_ecm_drt.clicked.connect(self.toggle_ecm_drt_decomposition)
        self.btn_ecm_drt.setMinimumHeight(34)
        self.btn_ecm_drt.setEnabled(False)

        self.btn_repeatability = QtWidgets.QPushButton("5. Repeatability Test")
        self.btn_repeatability.clicked.connect(self.open_repeatability_test)
        self.btn_repeatability.setMinimumHeight(34)
        self.btn_repeatability.setStyleSheet("background-color: #dbeafe;")
        self.btn_repeatability.setToolTip("Available only after a successful ECM fitting run")
        self.btn_repeatability.setEnabled(False)

        self.btn_export = QtWidgets.QPushButton("6. Export Results (.csv)")
        self.btn_export.clicked.connect(self.export_csv)
        self.btn_export.setMinimumHeight(34)
        self.btn_export.setEnabled(False)
        
        self.text_output = QtWidgets.QTextEdit()
        self.text_output.setReadOnly(True)
        self.text_output.setFont(QtGui.QFont("Consolas", 10))
        self.text_output.setMinimumHeight(75)
        self.text_output.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        
        top_buttons = QtWidgets.QHBoxLayout()
        top_buttons.setSpacing(4)
        top_buttons.addWidget(self.btn_import, stretch=3)
        top_buttons.addWidget(self.btn_clear_all, stretch=1)
        control_panel.addLayout(top_buttons)
        control_panel.addWidget(param_group)

        kk_buttons = QtWidgets.QHBoxLayout()
        kk_buttons.setSpacing(4)
        kk_buttons.addWidget(self.btn_run_kk, stretch=2)
        kk_buttons.addWidget(self.btn_exclude_points, stretch=1)
        kk_buttons.addWidget(self.btn_restore_points, stretch=1)
        control_panel.addLayout(kk_buttons)

        drt_buttons = QtWidgets.QHBoxLayout()
        drt_buttons.setSpacing(4)
        drt_buttons.addWidget(self.btn_run_drt, stretch=2)
        drt_buttons.addWidget(self.btn_lambda_sens, stretch=1)
        control_panel.addLayout(drt_buttons)

        ecm_buttons = QtWidgets.QHBoxLayout()
        ecm_buttons.setSpacing(4)
        ecm_buttons.addWidget(self.btn_run_cnls, stretch=2)
        ecm_buttons.addWidget(self.btn_ecm_drt, stretch=1)
        control_panel.addLayout(ecm_buttons)

        control_panel.addWidget(self.btn_repeatability)
        control_panel.addWidget(self.btn_export)
        control_panel.addWidget(QtWidgets.QLabel("<b>ECM Parsed Results & Error Metrics:</b>"))
        control_panel.addWidget(self.text_output)

        control_panel.addWidget(QtWidgets.QLabel("<b>Equivalent Circuit Model (ECM):</b>"))
        self.fig_ecm = plt.figure(figsize=(4, 2))
        self.canvas_ecm = FigureCanvas(self.fig_ecm)
        self.canvas_ecm.setMinimumHeight(75)
        self.canvas_ecm.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Preferred)
        self.ax_ecm = self.fig_ecm.add_subplot(111)
        self.ax_ecm.axis('off')
        control_panel.addWidget(self.canvas_ecm)
        control_panel.addStretch(1)
        
        plot_panel = QtWidgets.QVBoxLayout()
        self.figure = plt.figure(figsize=(9, 10))
        self.canvas = FigureCanvas(self.figure)
        self.canvas.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self.toolbar = NavigationToolbar(self.canvas, self)
        
        self.ax_eis = self.figure.add_subplot(211)
        self.ax_drt = self.figure.add_subplot(212)
        self.data_file_banner = self.figure.suptitle(
            "Data file: No data loaded", fontsize=11, fontweight='bold', color='#1f4e79', y=0.985
        )
        
        self.figure.subplots_adjust(left=0.12, right=0.95, top=0.90, bottom=0.10, hspace=0.35)
        
        self.ax_eis.set_title("Nyquist Plot", fontsize=11, loc='left', color='#333333')
        self.ax_eis.set_xlabel(r'$Z^{\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.grid(True, linestyle='--', alpha=0.6)
        
        self.ax_drt.set_title("DRT Curve", fontsize=11, loc='left', color='#333333')
        self.ax_drt.set_xlabel(r'$\tau / \rm s$')
        self.ax_drt.set_ylabel(r'$\gamma(\tau) / \Omega\cdot{rm cm}^2$')
        self.ax_drt.grid(True, linestyle='--', alpha=0.6)
        self.canvas.mpl_connect('button_press_event', self.on_plot_click)
        self.canvas.mpl_connect('pick_event', self.on_legend_pick)
        
        plot_panel.addWidget(self.toolbar)
        plot_panel.addWidget(self.canvas)

        control_scroll = QtWidgets.QScrollArea()
        control_scroll.setWidgetResizable(True)
        control_scroll.setFrameShape(QtWidgets.QFrame.NoFrame)
        control_scroll.setWidget(control_widget)
        control_scroll.setMinimumWidth(440)
        control_scroll.setSizePolicy(QtWidgets.QSizePolicy.Preferred, QtWidgets.QSizePolicy.Expanding)

        main_layout.addWidget(control_scroll, stretch=1)
        main_layout.addLayout(plot_panel, stretch=2)
        self.update_fitting_mode_controls()

    def toggle_lambda_input(self, text):
        self.line_lambda.setEnabled(text == "Custom")

    def update_data_file_banner(self):
        filename = self.current_data_filename or "No data loaded"
        self.data_file_banner.set_text(f"Data file: {filename}")
        self.canvas.draw_idle()

    def update_fitting_mode_controls(self):
        mode = self.cb_drt_constraint.currentText()
        use_ntau = mode != "EIS Only (Legacy)"
        use_r_area = mode == "DRT n/tau + weak R area"

        self.chk_zarc_n_constraint.setChecked(use_ntau)
        self.chk_zarc_tau_constraint.setChecked(use_ntau)
        self.chk_zarc_n_constraint.setEnabled(False)
        self.chk_zarc_tau_constraint.setEnabled(False)

        for widget in [self.line_n_window, self.line_n_prior_weight, self.line_tau_window, self.line_tau_prior_weight]:
            widget.setEnabled(use_ntau)
        self.line_r_prior_weight.setEnabled(use_r_area)

    def set_running(self, message):
        self._running_depth += 1
        self.statusBar().showMessage(f"Running... {message}")
        self.text_output.append(f"\nRunning... {message}\n")
        if self._running_depth == 1:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        QtWidgets.QApplication.processEvents()

    def clear_running(self, message="Ready"):
        self._running_depth = max(0, self._running_depth - 1)
        if self._running_depth == 0:
            QtWidgets.QApplication.restoreOverrideCursor()
            self.statusBar().showMessage(message, 5000)
        QtWidgets.QApplication.processEvents()

    def get_active_arrays(self):
        if self.raw_freq is None or self.data_include_mask is None:
            return None, None, None
        mask = self.data_include_mask
        return self.raw_freq[mask], self.raw_Z_prime[mask], self.raw_Z_double_prime[mask]

    def rebuild_active_eis_data(self):
        freq, z_re, z_im = self.get_active_arrays()
        if freq is None:
            self.eis_data = None
            return
        if len(freq) < 6:
            raise ValueError("At least 6 included EIS points are required.")
        self.eis_data = runs.EIS_object(freq, z_re, z_im)

    def invalidate_downstream_results(self, keep_kk=False):
        self.extracted_params = None
        self.cnls_params = None
        self.lambda_sensitivity = None
        self.error_metrics_drt = None
        self.error_metrics_cnls = None
        self.cnls_valid_mask = None
        self.drt_shape_metrics = None
        if hasattr(self, 'Z_cnls_fit'):
            delattr(self, 'Z_cnls_fit')
        if not keep_kk:
            self.kk_result = None
        self.show_ecm_drt_decomp = False
        self.ecm_drt_visibility = {}
        self._drt_legend_artists = {}
        self.btn_lambda_sens.setEnabled(False)
        self.btn_run_cnls.setEnabled(False)
        self.btn_ecm_drt.setEnabled(False)
        self.btn_ecm_drt.setChecked(False)
        self.btn_ecm_drt.setText("Show ECM-DRT Decomposition")
        self.btn_export.setEnabled(False)
        self.invalidate_repeatability()

    def invalidate_repeatability(self):
        self.repeatability_result = None
        if hasattr(self, 'btn_repeatability'):
            self.btn_repeatability.setEnabled(False)

    def plot_excluded_points(self, ax):
        if self.raw_freq is None or self.data_include_mask is None:
            return
        excluded = ~self.data_include_mask
        if np.any(excluded):
            ax.plot(
                self.raw_Z_prime[excluded],
                -self.raw_Z_double_prime[excluded],
                'x',
                color='red',
                markersize=9,
                markeredgewidth=2,
                label='Excluded'
            )

    def toggle_exclude_points_mode(self, checked):
        self.exclude_points_mode = bool(checked)
        if checked:
            self.btn_exclude_points.setText("Click Point to Exclude")
            self.statusBar().showMessage("Click a Nyquist data point to exclude it from DRT/ECM.")
        else:
            self.btn_exclude_points.setText("Edit Excluded Points")
            self.statusBar().showMessage("Point exclusion mode off.", 3000)

    def on_plot_click(self, event):
        if not self.exclude_points_mode or event.inaxes != self.ax_eis:
            return
        if self.raw_freq is None or self.data_include_mask is None:
            return
        included_idx = np.where(self.data_include_mask)[0]
        if included_idx.size <= 6:
            self.text_output.append("\nCannot exclude more points: at least 6 points are required.\n")
            return

        xy_data = np.column_stack([
            self.raw_Z_prime[included_idx],
            -self.raw_Z_double_prime[included_idx]
        ])
        xy_screen = self.ax_eis.transData.transform(xy_data)
        click = np.array([event.x, event.y], dtype=float)
        distances = np.sqrt(np.sum((xy_screen - click) ** 2, axis=1))
        nearest_pos = int(np.argmin(distances))
        if distances[nearest_pos] > 18:
            return

        raw_idx = int(included_idx[nearest_pos])
        self.data_include_mask[raw_idx] = False
        try:
            self.rebuild_active_eis_data()
            self.invalidate_downstream_results(keep_kk=False)
            self.btn_run_kk.setEnabled(True)
            self.btn_run_drt.setEnabled(True)
            self.btn_restore_points.setEnabled(True)
            self.text_output.append(
                f"\nExcluded point #{raw_idx}: f={self.raw_freq[raw_idx]:.4g} Hz, "
                f"Z'= {self.raw_Z_prime[raw_idx]:.4g}, Z''= {self.raw_Z_double_prime[raw_idx]:.4g}\n"
                "KK result was cleared. Re-run KK or continue to DRT with the included points.\n"
            )
            self.update_raw_plot()
        except Exception as exc:
            self.data_include_mask[raw_idx] = True
            self.text_output.append(f"\nPoint exclusion failed: {exc}\n")

    def on_legend_pick(self, event):
        label = self._drt_legend_artists.get(event.artist)
        if not label:
            return

        currently_visible = self.ecm_drt_visibility.get(label, True)
        self.ecm_drt_visibility[label] = not currently_visible
        show_cnls = hasattr(self, 'Z_cnls_fit') and self.cnls_params is not None
        self.update_plots(show_cnls=show_cnls)
        state = "shown" if self.ecm_drt_visibility[label] else "hidden"
        self.statusBar().showMessage(f"{label} {state}.", 2500)

    def setup_drt_legend_toggles(self, line_by_label):
        self._drt_legend_artists = {}
        legend = self.ax_drt.legend(frameon=False, fontsize=8)
        if legend is None:
            return

        handles = getattr(legend, 'legend_handles', None)
        if handles is None:
            handles = getattr(legend, 'legendHandles', [])

        for handle, text in zip(handles, legend.get_texts()):
            label = text.get_text()
            if label not in line_by_label:
                continue

            is_visible = self.ecm_drt_visibility.get(label, True)
            handle.set_alpha(0.95 if is_visible else 0.25)
            text.set_alpha(1.0 if is_visible else 0.35)

            handle.set_picker(8)
            text.set_picker(True)
            self._drt_legend_artists[handle] = label
            self._drt_legend_artists[text] = label

    def restore_excluded_points(self):
        if self.data_include_mask is None:
            return
        self.data_include_mask[:] = True
        try:
            self.rebuild_active_eis_data()
            self.invalidate_downstream_results(keep_kk=False)
            self.btn_run_kk.setEnabled(True)
            self.btn_run_drt.setEnabled(True)
            self.btn_restore_points.setEnabled(False)
            self.text_output.append("\nAll excluded points restored. KK/DRT/ECM results were cleared.\n")
            self.update_raw_plot()
        except Exception as exc:
            self.text_output.append(f"\nRestore failed: {exc}\n")

    def update_raw_plot(self):
        self.ax_eis.clear()
        self.ax_drt.clear()
        if self.eis_data:
            self.ax_eis.plot(
                self.eis_data.Z_prime_0,
                -self.eis_data.Z_double_prime_0,
                'o',
                mfc='none',
                mec='blue',
                alpha=0.7,
                label='Included'
            )
        self.plot_excluded_points(self.ax_eis)
        self.ax_eis.set_title("Nyquist Plot", fontsize=11, loc='left', color='#333333')
        self.ax_eis.set_xlabel(r'$Z^{\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.axis('equal')
        self.ax_eis.grid(True, linestyle='--', alpha=0.6)
        handles, labels = self.ax_eis.get_legend_handles_labels()
        if handles:
            self.ax_eis.legend(frameon=False)
        self.ax_drt.set_title("DRT Curve", fontsize=11, loc='left', color='#333333')
        self.ax_drt.set_xlabel(r'$\tau / \rm s$')
        self.ax_drt.set_ylabel(r'$\gamma(\tau) / \Omega\cdot{\rm cm}^2$')
        self.ax_drt.grid(True, linestyle='--', alpha=0.6)
        self.canvas.draw()

    def clear_all(self):
        self.eis_data = None
        self.current_data_filename = None
        self.raw_freq = None
        self.raw_Z_prime = None
        self.raw_Z_double_prime = None
        self.data_include_mask = None
        self.invalidate_downstream_results(keep_kk=False)
        self.exclude_points_mode = False
        self.btn_exclude_points.setChecked(False)
        self.btn_exclude_points.setText("Edit Excluded Points")
        self.btn_run_kk.setEnabled(False)
        self.btn_run_drt.setEnabled(False)
        self.btn_exclude_points.setEnabled(False)
        self.btn_restore_points.setEnabled(False)
        self.text_output.clear()
        self.ax_eis.clear()
        self.ax_drt.clear()
        self.ax_ecm.clear()
        self.ax_ecm.axis('off')
        self.update_raw_plot()
        self.update_data_file_banner()
        self.canvas_ecm.draw()
        self.statusBar().showMessage("Cleared.", 3000)

    def import_data(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Select EIS Data File", "", "Data Files (*.csv *.txt)")
        if path:
            try:
                loaded = runs.EIS_object.from_file(path)
                self.raw_freq = np.asarray(loaded.freq_0, dtype=float).copy()
                self.raw_Z_prime = np.asarray(loaded.Z_prime_0, dtype=float).copy()
                self.raw_Z_double_prime = np.asarray(loaded.Z_double_prime_0, dtype=float).copy()
                self.data_include_mask = np.ones(len(self.raw_freq), dtype=bool)
                self.rebuild_active_eis_data()
                self.current_data_filename = os.path.basename(path)
                self.text_output.setText(f"Loaded: {self.current_data_filename}\nFreq range: {np.max(self.eis_data.freq):.1f} Hz ~ {np.min(self.eis_data.freq):.3f} Hz")
                self.btn_run_kk.setEnabled(True)
                self.btn_run_drt.setEnabled(True)
                self.btn_exclude_points.setEnabled(False)
                self.btn_exclude_points.setChecked(False)
                self.btn_exclude_points.setText("Edit Excluded Points")
                self.btn_restore_points.setEnabled(False)
                self.invalidate_downstream_results(keep_kk=False)
                
                self.ax_eis.clear()
                self.ax_drt.clear()
                self.ax_ecm.clear()
                self.ax_ecm.axis('off')
                self.canvas_ecm.draw()
                self.update_raw_plot()
                self.update_data_file_banner()
            except Exception as e:
                self.text_output.setText(f"Import failed: {str(e)}")

    def run_kk_validation_gui(self):
        if not self.eis_data:
            return

        self.text_output.setText("Running Kramers-Kronig validation...\n")
        self.set_running("KK validation")

        try:
            self.rebuild_active_eis_data()
            self.kk_result = validate_eis_with_kk(self.eis_data.freq, self.eis_data.Z_exp)
            result = self.kk_result
            status = "PASS-like" if result['passed'] else "REVIEW"

            out_str = "========= STEP 0: KK Validation =========\n"
            out_str += f"Method              = {result['method']}\n"
            out_str += f"Status              = {status}\n"
            out_str += f"RC elements          = {result['num_RC']}\n"
            out_str += f"Global RMSE          = {result['rmse']:.4e} Ohm.cm2\n"
            out_str += f"Mean Residual Z'     = {result['mean_err_re']:.3f}%\n"
            out_str += f"Mean Residual Z''    = {result['mean_err_im']:.3f}%\n"
            out_str += f"Max |Residual|       = {result['max_abs_residual']:.3f}%\n"
            if np.isfinite(result.get('pseudo_chisqr', np.nan)):
                out_str += f"Pseudo chi-square    = {result['pseudo_chisqr']:.4e}\n"
            if np.isfinite(result.get('estimated_noise_pct', np.nan)):
                out_str += f"Estimated noise      = {result['estimated_noise_pct']:.3f}%\n"
            if np.isfinite(result.get('log_F_ext', np.nan)):
                out_str += f"log(F_ext)           = {result['log_F_ext']:.3f}\n"
            out_str += f"Admittance tested    = {result.get('admittance', False)}\n"
            out_str += "\nUse REVIEW as a data-quality warning, not as an automatic rejection.\n"

            self.text_output.setText(out_str)
            self.btn_exclude_points.setEnabled(True)
            self.update_kk_plots()
        except Exception as e:
            self.text_output.append(f"\nKK Validation Error: {str(e)}")
        finally:
            self.clear_running("KK validation finished")

    def update_kk_plots(self):
        if not self.eis_data or not self.kk_result:
            return

        self.ax_eis.clear()
        self.ax_drt.clear()

        Z_kk = self.kk_result['Z_fit']
        self.ax_eis.plot(self.eis_data.Z_prime_0, -self.eis_data.Z_double_prime_0, 'o', mfc='none', mec='blue', alpha=0.6, label='Included')
        self.ax_eis.plot(Z_kk.real, -Z_kk.imag, 'm-', linewidth=1.8, label='KK Fit')
        self.plot_excluded_points(self.ax_eis)
        self.ax_eis.set_title("Nyquist Plot - KK Validation", fontsize=11, loc='left', color='#333333')
        self.ax_eis.set_xlabel(r'$Z^{\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.axis('equal')
        self.ax_eis.grid(True, linestyle='--', alpha=0.6)
        self.ax_eis.legend(frameon=False)

        self.ax_drt.semilogx(self.eis_data.freq, self.kk_result['err_re_array'], 'o-', ms=3, label=r"$Z'$ residual")
        self.ax_drt.semilogx(self.eis_data.freq, self.kk_result['err_im_array'], 's-', ms=3, label=r"$Z''$ residual")
        self.ax_drt.axhline(0, color='grey', linestyle='--', linewidth=1.2)
        self.ax_drt.set_title("KK Residuals", fontsize=11, loc='left', color='#333333')
        self.ax_drt.set_xlabel(r'$f / \rm Hz$')
        self.ax_drt.set_ylabel('Residual (%)')
        self.ax_drt.grid(True, linestyle='--', alpha=0.6)
        self.ax_drt.legend(frameon=False)
        self.canvas.draw()

    def toggle_ecm_drt_decomposition(self, checked):
        self.show_ecm_drt_decomp = bool(checked)
        if self.show_ecm_drt_decomp:
            self.btn_ecm_drt.setText("Hide ECM-DRT Decomposition")
        else:
            self.btn_ecm_drt.setText("Show ECM-DRT Decomposition")

        if self.extracted_params:
            show_cnls = hasattr(self, 'Z_cnls_fit') and self.cnls_params is not None
            self.update_plots(show_cnls=show_cnls)

    def run_drt_analysis(self):
        if not self.eis_data: return
        self.text_output.setText("Computing E-DRT Matrix inversion...\n")
        self.set_running("E-DRT analysis")
        
        try:
            self.rebuild_active_eis_data()
            self.induct_used_val = 1 if self.cb_induct.currentIndex() == 1 else 0
            
            cv_method_ui = self.cb_reg.currentText()
            cv_method_pass = "custom" if cv_method_ui == "Custom" else cv_method_ui
            
            try:
                custom_lambda_val = float(self.line_lambda.text())
            except ValueError:
                self.text_output.append("❌ Invalid Lambda format. Using default 1e-3.")
                custom_lambda_val = 1e-3
            
            try:
                prom_val = float(self.line_prominence.text())
            except ValueError:
                self.text_output.append("❌ Invalid Prominence format. Using default 0.05.")
                prom_val = 0.05

            max_ind = self.spin_ind_peaks.value()
            sign_mode = self.cb_drt_sign_mode.currentData()
            boundary_text = self.line_negative_tau_start.text().strip()
            if runs.is_auto_drt_boundary(boundary_text):
                negative_tau_start = runs.DRT_BOUNDARY_AUTO
                self.line_negative_tau_start.setText("Auto")
            else:
                try:
                    negative_tau_start = float(boundary_text)
                    if not np.isfinite(negative_tau_start) or negative_tau_start <= 0:
                        raise ValueError
                except ValueError:
                    self.text_output.append("Invalid fourth-quadrant boundary. Using Auto.\n")
                    negative_tau_start = runs.DRT_BOUNDARY_AUTO
                    self.line_negative_tau_start.setText("Auto")

            self.eis_data.drt_sign_mode = sign_mode
            self.eis_data.negative_tau_start = negative_tau_start
            
            runs.simple_run(self.eis_data, rbf_type='Gaussian', data_used='Combined Re-Im Data', 
                            induct_used=self.induct_used_val, cv_type=cv_method_pass, reg_param=custom_lambda_val)
            
            tau = self.eis_data.out_tau_vec
            gamma = self.eis_data.gamma
            
            self.extracted_params = extract_extended_ecm_params(
                tau, gamma, self.eis_data.R, self.eis_data.L, 
                prominence_threshold=prom_val,
                max_ind_peaks=max_ind
            )
            
            if self.extracted_params["error"]:
                self.text_output.append(self.extracted_params["error"])
                return

            self.btn_run_cnls.setEnabled(True) 
            self.btn_lambda_sens.setEnabled(True)
            self.btn_ecm_drt.setEnabled(False)
            self.btn_ecm_drt.setChecked(False)
            self.btn_ecm_drt.setText("Show ECM-DRT Decomposition")
            self.btn_export.setEnabled(True)
            self.cnls_params = None 
            self.invalidate_repeatability()
            self.error_metrics_cnls = None
            self.lambda_sensitivity = None
            self.show_ecm_drt_decomp = False
            self.ecm_drt_visibility = {}
            self._drt_legend_artists = {}
            
            params = self.extracted_params
            
            # grab and backfill optimal Lambda
            if hasattr(self.eis_data, 'lambda_0'):
                lam_val = float(np.atleast_1d(self.eis_data.lambda_0)[0])
            elif hasattr(self.eis_data, 'out_dict_comb') and 'lambda_0' in self.eis_data.out_dict_comb:
                lam_val = float(np.atleast_1d(self.eis_data.out_dict_comb['lambda_0'])[0])
            else:
                lam_val = float(np.atleast_1d(self.eis_data.lambda_value)[0])
                
            if self.cb_reg.currentText() != "Custom":
                self.line_lambda.setText(f"{lam_val:.3e}")
            self.current_lambda_value = lam_val
            
            r_ohm_val = float(np.atleast_1d(params['R_ohm'])[0])
            l_val = float(np.atleast_1d(params['L'])[0])
            
            Z_drt_mod = self.eis_data.mu_Z_re + 1j * self.eis_data.mu_Z_im
            self.error_metrics_drt = calculate_error_metrics(Z_drt_mod, self.eis_data.Z_exp)
            
            out_str = f"========= STEP 1: E-DRT Priors (λ={lam_val:.2e}) =========\n"
            out_str += f"Lambda method = {self.cb_reg.currentText()}\n"
            out_str += f"{describe_lambda_strategy(self.cb_reg.currentText())}\n"
            constraint_meta = self.eis_data.drt_constraint_metadata
            out_str += f"DRT sign mode = {constraint_meta['sign_mode_label']}\n"
            out_str += f"Sign rule = {constraint_meta['rule']}\n"
            if constraint_meta.get('boundary_source') == 'auto_low_frequency_imaginary_crossover':
                out_str += (
                    "Auto fourth-quadrant boundary: "
                    f"Im(Z)=0 at {constraint_meta['crossover_frequency_hz']:.6g} Hz -> "
                    f"tau={constraint_meta['negative_tau_start']:.6g} s "
                    f"({constraint_meta['terminal_fourth_quadrant_point_count']} terminal points)\n"
                )
            elif constraint_meta.get('boundary_source') == 'manual_tau':
                out_str += f"Manual fourth-quadrant boundary: tau={constraint_meta['negative_tau_start']:.6g} s\n"
            out_str += (
                f"DRT coefficients: {constraint_meta['drt_nonnegative_count']} non-negative, "
                f"{constraint_meta['drt_nonpositive_count']} non-positive, "
                f"{constraint_meta['drt_signed_count']} free signed\n"
            )
            out_str += (
                "Low-frequency reconstructed-gamma <= 0 guards: "
                f"{constraint_meta['gamma_nonpositive_guard_count']} points\n"
            )
            out_str += (
                "Post-solve sign audit: "
                f"negative-side violation={constraint_meta['max_nonnegative_violation']:.3e}, "
                f"positive-side violation={constraint_meta['max_nonpositive_violation']:.3e}\n"
            )
            out_str += f"R_ohm = {r_ohm_val:.6e} Ohm.cm2\n"
            if self.induct_used_val: out_str += f"L_hf  = {l_val:.6e} H.cm2\n"
            out_str += "-"*48 + "\n"
            
            for i in range(params['num_cap']):
                out_str += f"[C-Peak {i+1}] R={params[f'R_cap{i+1}']:.2e} | n={params[f'n_cap{i+1}']:.2f} | f={1/(2*np.pi*params[f'tau_cap{i+1}']):.2f}Hz\n"
            for i in range(params['num_ind']):
                out_str += f"[I-Peak {i+1}] R={params[f'R_ind{i+1}']:.2e} | n={params[f'n_ind{i+1}']:.2f} | f={1/(2*np.pi*params[f'tau_ind{i+1}']):.2f}Hz\n"
            
            out_str += "-"*48 + "\n"
            out_str += summarize_peak_criteria(params)
            out_str += "========= E-DRT Reconstruction Metrics =========\n"
            out_str += summarize_metrics(self.error_metrics_drt)
            out_str += "\nPriors ready. Run Lambda Sensitivity if needed, then select Fitting Method and Click Run.\n"
            
            self.text_output.setText(out_str)
            self.update_plots(show_cnls=False)
            self.draw_ecm_diagram()

        except Exception as e:
            self.text_output.append(f"\nRuntime Error: {str(e)}")
        finally:
            self.clear_running("E-DRT analysis finished")

    def run_lambda_sensitivity_gui(self):
        if not self.eis_data or not self.extracted_params:
            return

        try:
            base_lambda = float(getattr(self, 'current_lambda_value', float(self.line_lambda.text())))
        except ValueError:
            base_lambda = 1e-3

        try:
            prom_val = float(self.line_prominence.text())
        except ValueError:
            prom_val = 0.05

        self.set_running("lambda sensitivity scan")

        try:
            self.lambda_sensitivity = run_lambda_sensitivity(
                self.eis_data.freq,
                self.eis_data.Z_exp,
                base_lambda,
                self.induct_used_val,
                self.spin_ind_peaks.value(),
                prom_val,
                drt_sign_mode=self.eis_data.drt_sign_mode,
                negative_tau_start=self.eis_data.negative_tau_start_requested,
            )

            sens = self.lambda_sensitivity
            out_str = "\n========= Lambda Sensitivity =========\n"
            out_str += f"DRT sign mode: {sens['drt_sign_mode']}\n"
            out_str += f"Fourth-quadrant tau start: {sens['negative_tau_start']:.6g} s\n"
            out_str += f"Boundary source: {sens['boundary_source']}\n"
            if np.isfinite(sens['crossover_frequency_hz']):
                out_str += f"Low-frequency Im(Z)=0 crossover: {sens['crossover_frequency_hz']:.6g} Hz\n"
            out_str += "Factors tested: 0.01x, 0.1x, 1x, 10x, 100x\n"
            out_str += f"Peak count range = {sens['peak_count_min']} to {sens['peak_count_max']}\n"
            out_str += f"S_Rp = std(R_dom)/mean(R_dom) = {sens['R_stability']:.3f}\n"
            out_str += f"S_tau = std(log10(tau_dom)) = {sens['log_tau_stability']:.3f} decades\n"
            out_str += "Rule of thumb: S_Rp < 0.2 and S_tau < 0.2 indicates stable dominant peaks.\n"
            out_str += "-"*64 + "\n"
            out_str += "factor | lambda | cap/ind | R_dom | f_dom(Hz) | RMSE | WRMSE\n"
            for row in sens['rows']:
                out_str += (
                    f"{row['factor']:>6.2g} | {row['lambda']:.2e} | "
                    f"{row['num_cap']}/{row['num_ind']} | "
                    f"{row['dominant_R']:.2e} | {row['dominant_freq']:.2e} | "
                    f"{row['rmse']:.2e} | {row['wrmse']:.2e}\n"
                )

            self.text_output.append(out_str)
        except Exception as e:
            self.text_output.append(f"\nLambda Sensitivity Error: {str(e)}")
        finally:
            self.clear_running("lambda sensitivity finished")

    def run_cnls_fitting(self):
        if not self.extracted_params:
            return

        self.invalidate_repeatability()

        fit_method = self.cb_fit_method.currentText()
        if "CNLS" in fit_method:
            self.text_output.append("\nStarting Fast CNLS Optimization...\n")
        else:
            self.text_output.append("\nStarting Global DE Optimization (Takes ~3s)...\n")
        self.set_running("ECM fitting")

        try:
            try:
                n_window = float(self.line_n_window.text())
            except ValueError:
                self.text_output.append("Invalid n window format. Using default 0.08.\n")
                n_window = 0.08
            n_window = float(np.clip(n_window, 0.02, 0.25))

            try:
                n_prior_weight = float(self.line_n_prior_weight.text())
            except ValueError:
                self.text_output.append("Invalid n prior weight format. Using default 0.05.\n")
                n_prior_weight = 0.05
            n_prior_weight = max(0.0, float(n_prior_weight))

            try:
                tau_window_decades = float(self.line_tau_window.text())
            except ValueError:
                self.text_output.append("Invalid tau window format. Using default 0.50 decades.\n")
                tau_window_decades = 0.50
            tau_window_decades = float(np.clip(tau_window_decades, 0.10, 1.50))

            try:
                tau_prior_weight = float(self.line_tau_prior_weight.text())
            except ValueError:
                self.text_output.append("Invalid tau prior weight format. Using default 0.01.\n")
                tau_prior_weight = 0.01
            tau_prior_weight = max(0.0, float(tau_prior_weight))

            try:
                r_prior_weight = float(self.line_r_prior_weight.text())
            except ValueError:
                self.text_output.append("Invalid R area weight format. Using default 0.02.\n")
                r_prior_weight = 0.02
            r_prior_weight = max(0.0, float(r_prior_weight))

            ds_idx = self.cb_downsample.currentIndex()
            target_pts = 0
            if ds_idx == 1:
                target_pts = 50
            elif ds_idx == 2:
                target_pts = 30

            result = fit_ecm_from_drt_priors(
                self.extracted_params,
                self.eis_data.freq,
                self.eis_data.Z_exp,
                self.induct_used_val,
                fit_method,
                self.cb_drt_constraint.currentText(),
                n_window=n_window,
                n_prior_weight=n_prior_weight,
                tau_window_decades=tau_window_decades,
                tau_prior_weight=tau_prior_weight,
                r_prior_weight=r_prior_weight,
                downsample_target=target_pts,
            )

            if result['downsample_message']:
                self.text_output.append(result['downsample_message'])
                QtWidgets.QApplication.processEvents()

            self.cnls_params = result['fit_params']
            self.Z_cnls_fit = result['Z_fit_full']
            self.error_metrics_cnls = result['error_metrics']
            self.cnls_valid_mask = result['valid_mask']
            self.drt_shape_metrics = calculate_drt_shape_metrics(
                self.eis_data.out_tau_vec, self.eis_data.gamma, self.cnls_params
            )

            self.text_output.append(format_ecm_fit_report(result))
            self.text_output.append(format_drt_shape_report(self.drt_shape_metrics))
            self.btn_ecm_drt.setEnabled(True)
            self.btn_repeatability.setEnabled(True)
            self.ecm_drt_visibility = {}
            self._drt_legend_artists = {}
            self.update_plots(show_cnls=True)
            self.draw_ecm_diagram()

        except Exception as e:
            self.text_output.append(f"\nFitting Runtime Error: {str(e)}")
        finally:
            self.clear_running("ECM fitting finished")

    def _repeatability_fit_config(self):
        """Capture the settings that produced the current main ECM fit."""
        cp = self.cnls_params
        ds_idx = self.cb_downsample.currentIndex()
        return {
            'fit_method': self.cb_fit_method.currentText(),
            'constraint_mode': self.cb_drt_constraint.currentText(),
            'n_window': float(cp.get('zarc_n_window', 0.08)),
            'n_prior_weight': float(cp.get('zarc_n_prior_weight', 0.05)),
            'tau_window_decades': float(cp.get('zarc_tau_window_decades', 0.50)),
            'tau_prior_weight': float(cp.get('zarc_tau_prior_weight', 0.01)),
            'r_prior_weight': float(cp.get('zarc_r_prior_weight', 0.02)),
            'downsample_target': 50 if ds_idx == 1 else (30 if ds_idx == 2 else 0),
            'reference_params': dict(cp),
            'drt_tau': np.asarray(self.eis_data.out_tau_vec, dtype=float).copy(),
            'drt_gamma': np.asarray(self.eis_data.gamma, dtype=float).copy(),
        }

    def open_repeatability_test(self):
        if not self.cnls_params or not self.extracted_params or not self.eis_data:
            QtWidgets.QMessageBox.information(
                self, 'Repeatability Test', 'Run Exact ECM Fitting successfully before starting this test.'
            )
            return
        settings = default_parameter_settings(self.extracted_params, bool(self.induct_used_val))
        dialog = RepeatabilityConfigDialog(
            settings, self.cb_fit_method.currentText(), self.cb_drt_constraint.currentText(), self
        )
        if dialog.exec_() != QtWidgets.QDialog.Accepted:
            return
        config = dialog.configuration()
        base_params = dict(self.extracted_params)
        for setting in config['parameter_settings']:
            base_params[setting['key']] = setting['base_value']

        progress = QtWidgets.QProgressDialog('Preparing repeatability test...', 'Cancel', 0, config['repeat_count'], self)
        progress.setWindowTitle('AutoEIS2ECM v1.3 - Repeatability Test')
        progress.setWindowModality(QtCore.Qt.WindowModal)
        progress.setMinimumDuration(0)
        progress.setValue(0)

        def update_progress(current, total, run):
            outcome = 'success' if run.get('success') else 'failed'
            progress.setLabelText(f'ECM fit {current}/{total}: {outcome}')
            progress.setValue(current)
            QtWidgets.QApplication.processEvents()

        self.btn_repeatability.setEnabled(False)
        self.set_running('repeatability test')
        try:
            self.repeatability_result = run_repeatability(
                base_params, config['parameter_settings'], self.eis_data.freq, self.eis_data.Z_exp,
                self.induct_used_val, self._repeatability_fit_config(),
                repeat_count=config['repeat_count'], random_seed=config['random_seed'], retries=config['retries'],
                progress_callback=update_progress, cancel_callback=progress.wasCanceled,
                test_mode=config['test_mode'], compare_eis_only=config['compare_eis_only'],
            )
            result = self.repeatability_result
            self.text_output.append(
                f"\nRepeatability test ({result['test_mode']}): "
                f"{result['successful_runs']}/{result['completed_runs']} successful, "
                f"{result['failed_runs']} failed."
            )
            if result.get('baseline_runs'):
                self.text_output.append(
                    f"Matched EIS Only comparison: {result['baseline_successful_runs']}/"
                    f"{len(result['baseline_runs'])} successful using the same sampled initial values."
                )
            if result['summary']:
                unstable = [item['parameter'] for item in result['summary'] if item['stability'] == 'Unstable']
                self.text_output.append(
                    'Unstable parameters: ' + (', '.join(unstable) if unstable else 'none under current thresholds')
                )
                self.repeatability_results_dialog = RepeatabilityResultsDialog(
                    result, export_callback=self.export_repeatability_gui, parent=self
                )
                self.repeatability_results_dialog.show()
            else:
                QtWidgets.QMessageBox.warning(self, 'Repeatability Test', 'No successful fitting run was available for statistics.')
        except Exception as exc:
            self.repeatability_result = None
            QtWidgets.QMessageBox.critical(self, 'Repeatability Test Error', str(exc))
            self.text_output.append(f"\nRepeatability test error: {exc}")
        finally:
            progress.close()
            self.btn_repeatability.setEnabled(self.cnls_params is not None)
            self.clear_running('repeatability test finished')

    def export_repeatability_gui(self):
        if not self.repeatability_result:
            return
        default_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
        os.makedirs(default_dir, exist_ok=True)
        data_stem = os.path.splitext(self.current_data_filename or 'EIS_data')[0]
        default_path = os.path.join(default_dir, f'{data_stem}_repeatability_results.zip')
        zip_path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, 'Save repeatability results package', default_path, 'ZIP Archives (*.zip)'
        )
        if not zip_path:
            return
        if not zip_path.lower().endswith('.zip'):
            zip_path += '.zip'
        try:
            with tempfile.TemporaryDirectory(prefix='autoeis_repeatability_') as directory:
                paths = export_repeatability_results(self.repeatability_result, directory)
                if self.repeatability_results_dialog is not None:
                    plot_path = os.path.join(directory, 'repeatability_plots.png')
                    self.repeatability_results_dialog.figure.savefig(plot_path, dpi=300, bbox_inches='tight')
                    paths['plot'] = plot_path
                    correlation_path = os.path.join(directory, 'repeatability_correlation.png')
                    self.repeatability_results_dialog.correlation_figure.savefig(
                        correlation_path, dpi=300, bbox_inches='tight'
                    )
                    paths['correlation'] = correlation_path
                    quality_path = os.path.join(directory, 'repeatability_fit_quality.png')
                    self.repeatability_results_dialog.quality_figure.savefig(
                        quality_path, dpi=300, bbox_inches='tight'
                    )
                    paths['fit_quality'] = quality_path
                create_repeatability_zip(
                    paths, zip_path, result=self.repeatability_result,
                    data_filename=self.current_data_filename,
                )
            self.text_output.append(f"\nRepeatability ZIP package exported to:\n{zip_path}")
            QtWidgets.QMessageBox.information(self, 'Export complete', zip_path)
        except Exception as exc:
            QtWidgets.QMessageBox.critical(self, 'Repeatability export failed', str(exc))

    def update_plots(self, show_cnls=False):
        self.ax_eis.clear()
        self.ax_drt.clear()
        
        self.ax_eis.grid(True, linestyle='--', alpha=0.6)
        self.ax_drt.grid(True, linestyle='--', alpha=0.6)
        
        self.ax_eis.plot(self.eis_data.Z_prime_0, -self.eis_data.Z_double_prime_0, 'o', mfc='none', mec='blue', alpha=0.6, label='Included')
        if self.kk_result and len(self.kk_result['Z_fit']) == len(self.eis_data.freq):
            Z_kk = self.kk_result['Z_fit']
            self.ax_eis.plot(Z_kk.real, -Z_kk.imag, color='magenta', linestyle=':', linewidth=1.5, label='KK Fit')
        self.ax_eis.plot(self.eis_data.mu_Z_re, -self.eis_data.mu_Z_im, 'k-', linewidth=1.5, label='E-DRT Pre-fit')
        if show_cnls and hasattr(self, 'Z_cnls_fit'):
            self.ax_eis.plot(self.Z_cnls_fit.real, -self.Z_cnls_fit.imag, 'r--', linewidth=2.5, label='ECM Exact Fit')
        self.plot_excluded_points(self.ax_eis)
        self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.axis('equal')
        self.ax_eis.legend(frameon=False)

        tau = self.eis_data.out_tau_vec
        gamma = self.eis_data.gamma
        params = self.extracted_params
        
        self.ax_drt.plot(tau, gamma, 'k-', linewidth=1.5, zorder=3)
        self.ax_drt.axhline(0, color='grey', linestyle='--', linewidth=1.5)
        if self.eis_data.drt_sign_mode == runs.DRT_SIGN_LOW_FREQUENCY_NONPOSITIVE:
            self.ax_drt.axvline(
                self.eis_data.negative_tau_start,
                color='#7b3294',
                linestyle=':',
                linewidth=1.3,
                alpha=0.85,
                label='Fourth-quadrant boundary',
            )
            self.ax_drt.text(
                self.eis_data.negative_tau_start,
                0.98,
                'Q4 boundary',
                transform=self.ax_drt.get_xaxis_transform(),
                rotation=90,
                va='top',
                ha='right',
                color='#7b3294',
                fontsize=8,
            )
        
        cmap_cap = matplotlib.colormaps['Set3']
        cmap_ind = matplotlib.colormaps['Pastel1']

        for i in range(params['num_cap']):
            p_idx, start, end = params['cap_peaks'][i], params['cap_bounds'][i], params['cap_bounds'][i+1]
            color_c = cmap_cap(i % 12) 
            self.ax_drt.plot(tau[p_idx], gamma[p_idx], '^', color=color_c, markeredgecolor='gray', markersize=8, zorder=4)
            self.ax_drt.fill_between(tau[start:end+1], 0, gamma[start:end+1], color=color_c, alpha=0.8)
            self.ax_drt.annotate(f'C{i+1}', (tau[p_idx], gamma[p_idx]), textcoords="offset points", xytext=(0,8), ha='center', fontsize=10, weight='bold')

        for i in range(params['num_ind']):
            p_idx, start, end = params['ind_peaks'][i], params['ind_bounds'][i], params['ind_bounds'][i+1]
            color_i = cmap_ind(i % 9) 
            self.ax_drt.plot(tau[p_idx], gamma[p_idx], 'v', color=color_i, markeredgecolor='gray', markersize=8, zorder=4)
            self.ax_drt.fill_between(tau[start:end+1], 0, gamma[start:end+1], color=color_i, alpha=0.8)
            self.ax_drt.annotate(f'I{i+1}', (tau[p_idx], gamma[p_idx]), textcoords="offset points", xytext=(0,-15), ha='center', fontsize=10, weight='bold')

        y_values = [gamma]
        if self.show_ecm_drt_decomp and self.cnls_params:
            components, gamma_sum = build_ecm_drt_decomposition(tau, self.cnls_params)
            cap_colors = matplotlib.colormaps['tab10']
            line_by_label = {}
            for idx, item in enumerate(components):
                if item['kind'] == 'ind':
                    color = '#d62728'
                    linestyle = ':'
                else:
                    color = cap_colors(idx % 10)
                    linestyle = '--'
                label = f"ECM {item['label']} DRT"
                visible = self.ecm_drt_visibility.get(label, True)
                line, = self.ax_drt.plot(
                    tau,
                    item['gamma'],
                    linestyle=linestyle,
                    color=color,
                    linewidth=1.2,
                    alpha=0.95,
                    label=label
                )
                line.set_visible(visible)
                line_by_label[label] = line
                if visible:
                    y_values.append(item['gamma'])

            if components:
                label = 'ECM DRT sum'
                visible = self.ecm_drt_visibility.get(label, True)
                line, = self.ax_drt.plot(
                    tau,
                    gamma_sum,
                    color='red',
                    linestyle='-',
                    linewidth=2.0,
                    alpha=0.9,
                    label=label
                )
                line.set_visible(visible)
                line_by_label[label] = line
                if visible:
                    y_values.append(gamma_sum)
                self.setup_drt_legend_toggles(line_by_label)

        y_all = np.concatenate([np.asarray(vals, dtype=float) for vals in y_values])
        gamma_max = np.nanmax(y_all)
        gamma_min = np.nanmin(y_all)
        y_range = gamma_max - gamma_min
        
        if y_range == 0:
            y_range = 1e-4
            
        self.ax_drt.set_ylim(gamma_min - 0.2 * y_range, gamma_max + 0.2 * y_range)

        self.ax_drt.set_xscale('log')
        self.ax_drt.set_xlabel(r'$\tau / \rm s$')
        self.ax_drt.set_ylabel(r'$\gamma(\tau) / \Omega\cdot{\rm cm}^2$')
        
        self.canvas.draw()

    def draw_ecm_diagram(self):
        """draw the equivalent circuit diagram"""
        self.ax_ecm.clear()
        self.ax_ecm.axis('off')
        
        # use the optimized parameters, if not, use the extracted initial parameters
        params = self.cnls_params if self.cnls_params else self.extracted_params
        if not params:
            self.canvas_ecm.draw()
            return
            
        x, y = 0, 0
        w_elem = 1.0 
        gap = 0.5    
        
        # 1. start terminal
        self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
        self.ax_ecm.plot(x, y, 'ko', mfc='w', markersize=6)
        x += gap
        
        # 2. high frequency inductance L
        if self.cb_induct.currentIndex() == 1:
            theta = np.linspace(np.pi, 0, 20)
            r = w_elem / 8
            for i in range(4):
                xc = x + r + i*2*r
                self.ax_ecm.plot(xc + r*np.cos(theta), y + r*np.sin(theta), 'k-', lw=2)
            self.ax_ecm.text(x + w_elem/2, y + 0.25, "$L_{hf}$", ha='center', va='bottom', fontsize=11)
            x += w_elem
            self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
            x += gap
            
        # 3. ohmic resistance R_ohm
        rx = np.linspace(x, x+w_elem, 7)
        ry = np.array([y, y+0.2, y-0.2, y+0.2, y-0.2, y+0.2, y])
        self.ax_ecm.plot(rx, ry, 'k-', lw=2)
        self.ax_ecm.text(x + w_elem/2, y + 0.35, "$R_{ohm}$", ha='center', va='bottom', fontsize=11)
        x += w_elem
        self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
        x += gap
        
        # ================= draw the CPE (<< shape) auxiliary function =================
        def draw_cpe_symbol(ax, center_x, center_y, color='k'):
            ax.plot([center_x-0.1, center_x-0.25], [center_y+0.2, center_y], color=color, lw=2)
            ax.plot([center_x-0.1, center_x-0.25], [center_y-0.2, center_y], color=color, lw=2)
            ax.plot([center_x+0.15, center_x], [center_y+0.2, center_y], color=color, lw=2)
            ax.plot([center_x+0.15, center_x], [center_y-0.2, center_y], color=color, lw=2)
        # ===============================================================

        # 4. capacitive maximum point circuit
        num_cap = params.get('num_cap', 0)
        for i in range(num_cap):
            self.ax_ecm.plot([x, x], [y-0.4, y+0.4], 'k-', lw=2)
            
            rx = np.linspace(x, x+w_elem, 7)
            ry = np.array([y+0.4, y+0.6, y+0.2, y+0.6, y+0.2, y+0.6, y+0.4])
            self.ax_ecm.plot(rx, ry, 'k-', lw=2)
            self.ax_ecm.text(x + w_elem/2, y+0.7, f"$R_{{{i+1}}}$", ha='center', va='bottom', fontsize=10)
            
            self.ax_ecm.plot([x, x+w_elem/2 - 0.25], [y-0.4, y-0.4], 'k-', lw=2)
            draw_cpe_symbol(self.ax_ecm, x + w_elem/2, y-0.4) 
            self.ax_ecm.plot([x+w_elem/2 + 0.15, x+w_elem], [y-0.4, y-0.4], 'k-', lw=2)
            self.ax_ecm.text(x + w_elem/2 - 0.05, y-0.8, f"$Q_{{{i+1}}}$", ha='center', va='top', fontsize=10)
            
            self.ax_ecm.plot([x+w_elem, x+w_elem], [y-0.4, y+0.4], 'k-', lw=2)
            x += w_elem
            self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
            x += gap
            
        # 5. inductive minimum point circuit
        num_ind = params.get('num_ind', 0)
        for i in range(num_ind):
            ind_color = '#d62728'
            self.ax_ecm.plot([x, x], [y-0.4, y+0.4], color=ind_color, lw=2)
            
            rx = np.linspace(x, x+w_elem, 7)
            ry = np.array([y+0.4, y+0.6, y+0.2, y+0.6, y+0.2, y+0.6, y+0.4])
            self.ax_ecm.plot(rx, ry, color=ind_color, lw=2)
            
            label_suffix = f"{i+1}" if num_ind > 1 else "1" 
            self.ax_ecm.text(x + w_elem/2, y+0.7, f"$R_{{ind{label_suffix}}}$", ha='center', va='bottom', fontsize=10, color=ind_color)
            
            self.ax_ecm.plot([x, x+w_elem/2 - 0.25], [y-0.4, y-0.4], color=ind_color, lw=2)
            draw_cpe_symbol(self.ax_ecm, x + w_elem/2, y-0.4, color=ind_color)
            self.ax_ecm.plot([x+w_elem/2 + 0.15, x+w_elem], [y-0.4, y-0.4], color=ind_color, lw=2)
            
            self.ax_ecm.text(x + w_elem/2 - 0.05, y-0.8, f"$Q_{{ind{label_suffix}}}$", ha='center', va='top', fontsize=10, color=ind_color)
            
            self.ax_ecm.plot([x+w_elem, x+w_elem], [y-0.4, y+0.4], color=ind_color, lw=2)
            x += w_elem
            self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
            x += gap

        # 6. end terminal
        self.ax_ecm.plot(x, y, 'ko', mfc='w', markersize=6)
        
        self.ax_ecm.set_xlim(-0.5, x + 0.5)
        self.ax_ecm.set_ylim(-1.0, 1.0)
        self.ax_ecm.set_aspect('equal', adjustable='box') # eliminate warning
        
        self.canvas_ecm.draw()

    def export_csv(self):
        if not self.cnls_params or not self.eis_data: return
        default_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
        os.makedirs(default_dir, exist_ok=True)
        default_path = os.path.join(default_dir, "EIS_Fit_Full_Results.csv")
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save Comprehensive Results", default_path, "CSV Files (*.csv)")
        
        if path:
            params = self.extracted_params
            try:
                lam_val = float(np.atleast_1d(self.eis_data.lambda_value)[0])
                
                with open(path, mode='w', newline='', encoding='utf-8') as file:
                    writer = csv.writer(file)
                    cp = self.cnls_params
                    
                    writer.writerow(["### SECTION 1: ECM PARAMETERS (DRT PRIORS vs FIT) ###"])
                    writer.writerow([f"Lambda:", lam_val])
                    writer.writerow(["Lambda method", self.cb_reg.currentText()])
                    writer.writerow(["Lambda strategy", describe_lambda_strategy(self.cb_reg.currentText())])
                    sign_meta = getattr(self.eis_data, 'drt_constraint_metadata', {})
                    writer.writerow(["DRT sign mode", sign_meta.get('sign_mode_label', '')])
                    writer.writerow(["DRT sign rule", sign_meta.get('rule', '')])
                    writer.writerow(["Fourth-quadrant tau start (s)", sign_meta.get('negative_tau_start', np.nan)])
                    writer.writerow(["Fourth-quadrant boundary source", sign_meta.get('boundary_source', '')])
                    writer.writerow(["Low-frequency Im(Z)=0 crossover (Hz)", sign_meta.get('crossover_frequency_hz', np.nan)])
                    writer.writerow(["Terminal fourth-quadrant point count", sign_meta.get('terminal_fourth_quadrant_point_count', 0)])
                    writer.writerow(["DRT non-negative coefficient count", sign_meta.get('drt_nonnegative_count', 0)])
                    writer.writerow(["DRT non-positive coefficient count", sign_meta.get('drt_nonpositive_count', 0)])
                    writer.writerow(["DRT free-signed coefficient count", sign_meta.get('drt_signed_count', 0)])
                    writer.writerow(["Reconstructed gamma non-negative guard count", sign_meta.get('gamma_nonnegative_guard_count', 0)])
                    writer.writerow(["Reconstructed gamma non-positive guard count", sign_meta.get('gamma_nonpositive_guard_count', 0)])
                    writer.writerow(["Max gamma>=0 constraint violation", sign_meta.get('max_nonnegative_violation', np.nan)])
                    writer.writerow(["Max gamma<=0 constraint violation", sign_meta.get('max_nonpositive_violation', np.nan)])
                    writer.writerow(["Sign audit tolerance", sign_meta.get('sign_audit_tolerance', np.nan)])
                    writer.writerow(["ECM prior source", params.get('prior_source', 'Peak area')])
                    writer.writerow(["Fitting target", cp.get('constraint_mode', 'EIS Only (Rollback)')])
                    writer.writerow(["ZARC n constraint enabled", cp.get('zarc_n_constraint_enabled', False)])
                    writer.writerow(["ZARC n window", cp.get('zarc_n_window', np.nan)])
                    writer.writerow(["ZARC n prior weight", cp.get('zarc_n_prior_weight', np.nan)])
                    writer.writerow(["ZARC tau constraint enabled", cp.get('zarc_tau_constraint_enabled', False)])
                    writer.writerow(["ZARC tau window decades", cp.get('zarc_tau_window_decades', np.nan)])
                    writer.writerow(["ZARC tau prior weight", cp.get('zarc_tau_prior_weight', np.nan)])
                    writer.writerow(["ZARC R area preservation enabled", cp.get('zarc_r_area_constraint_enabled', False)])
                    writer.writerow(["ZARC R prior weight", cp.get('zarc_r_prior_weight', np.nan)])
                    writer.writerow(["EIS Rpol reference (Ohm.cm2)", cp.get('rpol_eis_limit', np.nan)])
                    writer.writerow(["EIS Rpol method", cp.get('rpol_method', "")])
                    writer.writerow(["EIS R_high intercept (Ohm.cm2)", cp.get('rpol_r_high', np.nan)])
                    writer.writerow(["EIS R_low intercept (Ohm.cm2)", cp.get('rpol_r_low', np.nan)])
                    writer.writerow(["EIS Rpol intercept count", cp.get('rpol_num_intercepts', 0)])
                    writer.writerow(["ECM Rpol sum(R_cap) (Ohm.cm2)", cp.get('rpol_ecm', np.nan)])
                    writer.writerow(["ECM/EIS Rpol ratio", cp.get('rpol_ratio', np.nan)])
                    writer.writerow(["ECM-EIS Rpol relative error", cp.get('rpol_rel_err', np.nan)])
                     
                    writer.writerow(["Parameter", "DRT_Guess_Value", "DRT_n_value", "Fitted_Value", "Fit_n_value", "Unit"])
                    
                    writer.writerow(["R_ohm", float(np.atleast_1d(params['R_ohm'])[0]), "", cp['R_ohm'], "", "Ohm.cm2"])
                    if self.induct_used_val: 
                        writer.writerow(["L_hf", float(np.atleast_1d(params['L'])[0]), "", cp['L'], "", "H.cm2"])
                    
                    for i in range(params['num_cap']):
                        writer.writerow([f"C_Peak_{i+1}_Rp", params[f'R_cap{i+1}'], params[f'n_cap{i+1}'], cp[f'R_cap{i+1}'], cp[f'n_cap{i+1}'], "Ohm.cm2"])
                        writer.writerow([f"C_Peak_{i+1}_tau", params[f'tau_cap{i+1}'], "", cp[f'tau_cap{i+1}'], "", "s"])
                        
                    for i in range(params['num_ind']):
                        writer.writerow([f"I_Peak_{i+1}_Rp", params[f'R_ind{i+1}'], params[f'n_ind{i+1}'], cp[f'R_ind{i+1}'], cp[f'n_ind{i+1}'], "Ohm.cm2"])
                        writer.writerow([f"I_Peak_{i+1}_tau", params[f'tau_ind{i+1}'], "", cp[f'tau_ind{i+1}'], "", "s"])
                        
                    writer.writerow([])

                    writer.writerow(["### SECTION 1.2: PEAK DETECTION CRITERIA ###"])
                    criteria = params.get('peak_criteria', {})
                    for key in [
                        'user_prominence_fraction', 'noise_floor', 'max_abs_gamma',
                        'cap_prominence_threshold', 'ind_prominence_threshold',
                        'distance_points', 'cap_candidates', 'ind_candidates',
                        'cap_boundary_candidates', 'ind_boundary_candidates',
                        'cap_kept_max', 'ind_kept_max', 'boundary_peak_rule'
                    ]:
                        writer.writerow([key, criteria.get(key, "")])
                    writer.writerow(["pseudo_peak_filter", "prominence threshold + distance rule + boundary endpoints + top-ranked peak cap"])
                    writer.writerow([])

                    if cp.get('zarc_prior_specs', []):
                        writer.writerow(["### SECTION 1.3: ZARC N/TAU CONSTRAINTS ###"])
                        writer.writerow([
                            "Element", "Kind",
                            "R_DRT_target", "R_lower", "R_upper", "R_fit", "R_fit_over_R_DRT",
                            "n_DRT_target", "n_lower", "n_upper", "n_fit", "n_fit_minus_n_DRT",
                            "tau_DRT_target_s", "tau_lower_s", "tau_upper_s", "tau_fit_s",
                            "log10_tau_fit_over_tau_DRT"
                        ])
                        for spec in cp.get('zarc_prior_specs', []):
                            label = spec.get('label', '')
                            kind = spec.get('kind', '')
                            idx = label[1:] if len(label) > 1 else ''
                            n_fit_key = f"n_{kind}{idx}" if kind and idx else ''
                            tau_fit_key = f"tau_{kind}{idx}" if kind and idx else ''
                            r_fit_key = f"R_{kind}{idx}" if kind and idx else ''
                            r_fit = cp.get(r_fit_key, np.nan)
                            n_fit = cp.get(n_fit_key, np.nan)
                            tau_fit = cp.get(tau_fit_key, np.nan)
                            r_target = spec.get('r_target', np.nan)
                            n_target = spec.get('n_target', np.nan)
                            tau_target = spec.get('tau_target', np.nan)
                            writer.writerow([
                                label,
                                kind,
                                r_target,
                                spec.get('r_lower', np.nan),
                                spec.get('r_upper', np.nan),
                                r_fit,
                                r_fit / r_target if np.isfinite(r_fit) and np.isfinite(r_target) and abs(r_target) > np.finfo(float).eps else np.nan,
                                n_target,
                                spec.get('n_lower', np.nan),
                                spec.get('n_upper', np.nan),
                                n_fit,
                                n_fit - n_target if np.isfinite(n_fit) and np.isfinite(n_target) else np.nan,
                                tau_target,
                                spec.get('tau_lower', np.nan),
                                spec.get('tau_upper', np.nan),
                                tau_fit,
                                np.log10(tau_fit / tau_target) if np.isfinite(tau_fit) and np.isfinite(tau_target) and tau_fit > 0 and tau_target > 0 else np.nan
                            ])
                        writer.writerow([])

                    if cp.get('fit_diagnostics', []):
                        writer.writerow(["### SECTION 1.4: ZARC FIT DIAGNOSTICS ###"])
                        writer.writerow([
                            "Element", "Kind", "R_DRT", "R_fit", "R_fit_over_R_DRT", "R_bound_fraction",
                            "tau_DRT", "tau_fit", "tau_fit_over_tau_DRT", "tau_bound_fraction",
                            "n_DRT", "n_fit", "n_fit_minus_n_DRT", "n_bound_fraction", "warnings"
                        ])
                        for item in cp.get('fit_diagnostics', []):
                            writer.writerow([
                                item.get('label', ''),
                                item.get('kind', ''),
                                item.get('R_drt', np.nan),
                                item.get('R_fit', np.nan),
                                item.get('R_ratio', np.nan),
                                item.get('R_bound_fraction', np.nan),
                                item.get('tau_drt', np.nan),
                                item.get('tau_fit', np.nan),
                                item.get('tau_ratio', np.nan),
                                item.get('tau_bound_fraction', np.nan),
                                item.get('n_drt', np.nan),
                                item.get('n_fit', np.nan),
                                item.get('n_delta', np.nan),
                                item.get('n_bound_fraction', np.nan),
                                item.get('warnings', '')
                            ])
                        writer.writerow([])

                    if self.lambda_sensitivity:
                        writer.writerow(["### SECTION 1.5: LAMBDA SENSITIVITY ###"])
                        writer.writerow(["base_lambda", self.lambda_sensitivity['base_lambda']])
                        writer.writerow(["DRT_sign_mode", self.lambda_sensitivity['drt_sign_mode']])
                        writer.writerow(["fourth_quadrant_tau_start_s", self.lambda_sensitivity['negative_tau_start']])
                        writer.writerow(["fourth_quadrant_boundary_source", self.lambda_sensitivity['boundary_source']])
                        writer.writerow(["low_frequency_imaginary_crossover_hz", self.lambda_sensitivity['crossover_frequency_hz']])
                        writer.writerow(["terminal_fourth_quadrant_point_count", self.lambda_sensitivity['terminal_fourth_quadrant_point_count']])
                        writer.writerow(["S_Rp", self.lambda_sensitivity['R_stability']])
                        writer.writerow(["S_tau_log10_decades", self.lambda_sensitivity['log_tau_stability']])
                        writer.writerow(["peak_count_min", self.lambda_sensitivity['peak_count_min']])
                        writer.writerow(["peak_count_max", self.lambda_sensitivity['peak_count_max']])
                        writer.writerow(["factor", "lambda", "num_cap", "num_ind", "dominant_R", "dominant_tau", "dominant_freq", "RMSE", "WRMSE", "mean_err_re", "mean_err_im"])
                        for row_sens in self.lambda_sensitivity['rows']:
                            writer.writerow([
                                row_sens['factor'], row_sens['lambda'], row_sens['num_cap'], row_sens['num_ind'],
                                row_sens['dominant_R'], row_sens['dominant_tau'], row_sens['dominant_freq'],
                                row_sens['rmse'], row_sens['wrmse'], row_sens['mean_err_re'], row_sens['mean_err_im']
                            ])
                        writer.writerow([])
                         
                    writer.writerow(["### SECTION 1.6: ERROR METRICS ###"])
                    if self.kk_result:
                        writer.writerow(["KK method", self.kk_result['method']])
                        writer.writerow(["KK status", "PASS-like" if self.kk_result['passed'] else "REVIEW"])
                        writer.writerow(["KK RC elements", self.kk_result['num_RC']])
                        writer.writerow(["KK RMSE (Ohm.cm2)", self.kk_result['rmse']])
                        writer.writerow(["KK mean residual Z' (%)", self.kk_result['mean_err_re']])
                        writer.writerow(["KK mean residual Z'' (%)", self.kk_result['mean_err_im']])
                        writer.writerow(["KK max residual magnitude (%)", self.kk_result['max_abs_residual']])
                        writer.writerow(["KK pseudo chi-square", self.kk_result.get('pseudo_chisqr', np.nan)])
                        writer.writerow(["KK estimated noise (%)", self.kk_result.get('estimated_noise_pct', np.nan)])
                    if self.error_metrics_drt:
                        writer.writerow(["E-DRT RMSE (Ohm.cm2)", self.error_metrics_drt['rmse']])
                        writer.writerow(["E-DRT MAE (Ohm.cm2)", self.error_metrics_drt['mae']])
                        writer.writerow(["E-DRT WRMSE", self.error_metrics_drt['wrmse']])
                        writer.writerow(["E-DRT NRMSE", self.error_metrics_drt['nrmse']])
                        writer.writerow(["E-DRT weighted chi-square", self.error_metrics_drt['chi_square']])
                        writer.writerow(["E-DRT reduced weighted chi-square", self.error_metrics_drt['chi_square_reduced']])
                        writer.writerow(["E-DRT Max Residual (%)", self.error_metrics_drt['max_abs_residual']])
                        writer.writerow(["E-DRT P95 Residual (%)", self.error_metrics_drt['p95_abs_residual']])
                    if self.error_metrics_cnls:
                        writer.writerow(["Fitting RMSE (Ohm.cm2)", self.error_metrics_cnls['rmse']])
                        writer.writerow(["Fitting MAE (Ohm.cm2)", self.error_metrics_cnls['mae']])
                        writer.writerow(["Fitting WRMSE", self.error_metrics_cnls['wrmse']])
                        writer.writerow(["Fitting NRMSE", self.error_metrics_cnls['nrmse']])
                        writer.writerow(["Fitting weighted chi-square", self.error_metrics_cnls['chi_square']])
                        writer.writerow(["Fitting reduced weighted chi-square", self.error_metrics_cnls['chi_square_reduced']])
                        writer.writerow(["Fitting Max Residual (%)", self.error_metrics_cnls['max_abs_residual']])
                        writer.writerow(["Fitting P95 Residual (%)", self.error_metrics_cnls['p95_abs_residual']])
                        writer.writerow(["Fitting AIC", self.error_metrics_cnls['aic']])
                        writer.writerow(["Fitting BIC", self.error_metrics_cnls['bic']])
                    writer.writerow([])

                    writer.writerow(["### SECTION 1.7: EXCLUDED RAW EIS POINTS ###"])
                    writer.writerow(["Raw_Index", "Included", "Freq (Hz)", "Z_Re (Ohm.cm2)", "Z_Im (Ohm.cm2)"])
                    if self.raw_freq is not None and self.data_include_mask is not None:
                        for raw_idx in range(len(self.raw_freq)):
                            writer.writerow([
                                raw_idx,
                                bool(self.data_include_mask[raw_idx]),
                                self.raw_freq[raw_idx],
                                self.raw_Z_prime[raw_idx],
                                self.raw_Z_double_prime[raw_idx]
                            ])
                    writer.writerow([])

                    if self.drt_shape_metrics:
                        sm = self.drt_shape_metrics
                        writer.writerow(["### SECTION 1.8: ECM-DRT SHAPE CONSISTENCY ###"])
                        writer.writerow(["Metric", "Value", "Meaning"])
                        shape_rows = [
                            ("normalized_shape_error", "full signed DRT normalized L2 error"),
                            ("cap_shape_error", "capacitive DRT normalized L2 error"),
                            ("ind_shape_error", "inductive DRT normalized L2 error"),
                            ("cap_area_relative_error", "capacitive peak-area relative error"),
                            ("ind_area_relative_error", "inductive peak-area relative error"),
                            ("cap_dominant_tau_shift_decades", "capacitive dominant-peak log10 tau shift"),
                            ("ind_dominant_tau_shift_decades", "inductive dominant-peak log10 tau shift"),
                        ]
                        for key, meaning in shape_rows:
                            writer.writerow([key, sm.get(key, np.nan), meaning])
                        writer.writerow([])

                    if self.repeatability_result:
                        rr = self.repeatability_result
                        writer.writerow(["### SECTION 1.9: ECM REPEATABILITY SUMMARY ###"])
                        writer.writerow(["requested_runs", rr['requested_runs']])
                        writer.writerow(["completed_runs", rr['completed_runs']])
                        writer.writerow(["successful_runs", rr['successful_runs']])
                        writer.writerow(["failed_runs", rr['failed_runs']])
                        writer.writerow(["cancelled", rr['cancelled']])
                        writer.writerow(["random_seed", rr['random_seed']])
                        writer.writerow(["test_mode", rr.get('test_mode', '')])
                        writer.writerow(["matched_eis_only_comparison", rr.get('compare_eis_only', False)])
                        writer.writerow([
                            "parameter", "count", "mean_plus_minus_SD", "mean", "delta_SD", "unit",
                            "median", "CV_percent",
                            "q05", "q25", "q75", "q95", "main_fit_reference",
                            "median_bias_percent", "stability"
                        ])
                        for item in rr['summary']:
                            writer.writerow([
                                item['parameter'], item['count'], item['mean_pm_sd'], item['mean'], item['delta_sd'],
                                item['unit'], item['median'], item['cv_percent'],
                                item['q05'], item['q25'], item['q75'], item['q95'],
                                item['reference'], item['median_bias_percent'], item['stability']
                            ])
                        writer.writerow([])
                        if rr.get('baseline_summary'):
                            writer.writerow(["Matched EIS Only summary (same sampled initial values)"])
                            writer.writerow([
                                "parameter", "count", "mean_plus_minus_SD", "mean", "delta_SD", "unit",
                                "median", "CV_percent", "q05", "q25", "q75", "q95",
                                "main_fit_reference", "median_bias_percent", "stability"
                            ])
                            for item in rr['baseline_summary']:
                                writer.writerow([
                                    item['parameter'], item['count'], item['mean_pm_sd'], item['mean'],
                                    item['delta_sd'], item['unit'], item['median'], item['cv_percent'],
                                    item['q05'], item['q25'], item['q75'], item['q95'], item['reference'],
                                    item['median_bias_percent'], item['stability']
                                ])
                            writer.writerow([])
                     
                    writer.writerow(["### SECTION 2: EIS CURVES & RESIDUALS ###"])
                    has_kk_export = self.kk_result is not None and len(self.kk_result['Z_fit']) == len(self.eis_data.freq)
                    headers = [
                        "Freq_exp (Hz)", "Z_Re_exp (Ohm.cm2)", "Z_Im_exp (Ohm.cm2)", 
                        "Z_Re_KK_fit (Ohm.cm2)", "Z_Im_KK_fit (Ohm.cm2)",
                        "Err_Re_KK (%)", "Err_Im_KK (%)",
                        "Z_Re_DRT_fit (Ohm.cm2)", "Z_Im_DRT_fit (Ohm.cm2)",
                        "Err_Re_DRT (%)", "Err_Im_DRT (%)",
                        "Z_Re_Fit (Ohm.cm2)", "Z_Im_Fit (Ohm.cm2)", "Err_Re_Fit (%)", "Err_Im_Fit (%)"
                    ]
                    writer.writerow(headers)
                    
                    for i in range(len(self.eis_data.freq)):
                        row = [
                            self.eis_data.freq[i], self.eis_data.Z_prime_0[i], self.eis_data.Z_double_prime_0[i],
                            self.kk_result['Z_fit'].real[i] if has_kk_export else np.nan,
                            self.kk_result['Z_fit'].imag[i] if has_kk_export else np.nan,
                            self.kk_result['err_re_array'][i] if has_kk_export else np.nan,
                            self.kk_result['err_im_array'][i] if has_kk_export else np.nan,
                            self.eis_data.mu_Z_re[i], self.eis_data.mu_Z_im[i],
                            self.error_metrics_drt['err_re_array'][i] if self.error_metrics_drt else np.nan,
                            self.error_metrics_drt['err_im_array'][i] if self.error_metrics_drt else np.nan,
                            self.Z_cnls_fit.real[i], self.Z_cnls_fit.imag[i],
                            self.error_metrics_cnls['err_re_array'][i] if self.error_metrics_cnls else np.nan,
                            self.error_metrics_cnls['err_im_array'][i] if self.error_metrics_cnls else np.nan
                        ]
                        writer.writerow(row)
                    writer.writerow([])
                    
                    writer.writerow(["### SECTION 3: DRT CURVES ###"])
                    ecm_components, ecm_gamma_sum = build_ecm_drt_decomposition(self.eis_data.out_tau_vec, self.cnls_params)
                    drt_headers = [
                        "Tau_DRT (s)",
                        "Freq_DRT (Hz)",
                        "Gamma_EIS_DRT (Ohm.cm2)",
                        "Gamma_ECM_sum_fit (Ohm.cm2)"
                    ]
                    drt_headers.extend([f"Gamma_ECM_{item['label']}_fit (Ohm.cm2)" for item in ecm_components])
                    writer.writerow(drt_headers)
                    for i in range(len(self.eis_data.out_tau_vec)):
                        row = [
                            self.eis_data.out_tau_vec[i],
                            1 / (2 * np.pi * self.eis_data.out_tau_vec[i]),
                            self.eis_data.gamma[i],
                            ecm_gamma_sum[i]
                        ]
                        row.extend([item['gamma'][i] for item in ecm_components])
                        writer.writerow(row)
                        
                self.text_output.append(f"\n✅ All data successfully exported to CSV:\n{path}")
            except Exception as e:
                self.text_output.append(f"\n❌ Export failed: {str(e)}")

if __name__ == "__main__":
    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_EnableHighDpiScaling, True)
    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_UseHighDpiPixmaps, True)
    app = QtWidgets.QApplication(sys.argv)
    window = AdvancedDRTGUI()
    window.show()
    sys.exit(app.exec_())
