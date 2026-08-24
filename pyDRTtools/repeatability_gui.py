# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

"""Qt dialogs for configuring and reviewing ECM repeatability tests."""

import csv
import os

import numpy as np
from PyQt5 import QtCore, QtWidgets
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter

from .repeatability_analysis import sample_initial_parameters


DISTRIBUTIONS = ('Fixed', 'Uniform', 'Normal', 'Log-uniform')


def _display_exponent(values):
    """Choose one explicit exponent without Matplotlib's ambiguous +offset."""
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return 0
    maximum = float(np.max(np.abs(finite)))
    if maximum == 0.0 or 1e-3 <= maximum < 1e4:
        return 0
    return int(np.floor(np.log10(maximum)))


def _format_value_axis(axis, axis_name, parameter, values, exponent=None):
    """Show absolute tick values at one shared order of magnitude."""
    exponent = _display_exponent(values) if exponent is None else int(exponent)
    scale = 10.0 ** exponent
    formatter = FuncFormatter(lambda value, _position: f'{value / scale:.6g}')
    target_axis = axis.xaxis if axis_name == 'x' else axis.yaxis
    target_axis.set_major_formatter(formatter)
    target_axis.get_offset_text().set_visible(False)
    label = parameter if exponent == 0 else rf'{parameter} ($\times 10^{{{exponent}}}$)'
    if axis_name == 'x':
        axis.set_xlabel(label)
    else:
        axis.set_ylabel(label)
    return exponent


class RepeatabilityConfigDialog(QtWidgets.QDialog):
    def __init__(self, parameter_settings, fit_method, constraint_mode, parent=None):
        super().__init__(parent)
        self.setWindowTitle('AutoEIS2ECM v1.3 - Repeatability Test Settings')
        self.resize(980, 560)
        self._settings = parameter_settings
        self._constraint_mode = constraint_mode

        layout = QtWidgets.QVBoxLayout(self)
        intro = QtWidgets.QLabel(
            'Review the DRT-derived starting values and define how each value is perturbed. '
            'Each repeat starts independently from a newly sampled parameter set.'
        )
        intro.setWordWrap(True)
        layout.addWidget(intro)

        form = QtWidgets.QFormLayout()
        self.spin_runs = QtWidgets.QSpinBox()
        self.spin_runs.setRange(2, 500)
        self.spin_runs.setValue(200)
        self.spin_seed = QtWidgets.QSpinBox()
        self.spin_seed.setRange(0, 2_147_483_647)
        self.spin_seed.setValue(42)
        self.spin_retries = QtWidgets.QSpinBox()
        self.spin_retries.setRange(0, 5)
        self.spin_retries.setValue(0)
        self.combo_test_mode = QtWidgets.QComboBox()
        self.combo_test_mode.addItems(['Initialization Robustness', 'DRT Prior Robustness'])
        self.combo_test_mode.setToolTip(
            'Initialization Robustness perturbs optimizer p0 while keeping DRT priors fixed. '
            'DRT Prior Robustness perturbs both the DRT prior centers and p0.'
        )
        self.check_compare_eis_only = QtWidgets.QCheckBox('Use the same sampled initial values for a paired EIS Only fit')
        self.check_compare_eis_only.setChecked(constraint_mode != 'EIS Only (Legacy)')
        self.check_compare_eis_only.setEnabled(constraint_mode != 'EIS Only (Legacy)')
        form.addRow('Repeat count:', self.spin_runs)
        form.addRow('Random seed:', self.spin_seed)
        form.addRow('Retries after failure:', self.spin_retries)
        form.addRow('Test mode:', self.combo_test_mode)
        form.addRow('Matched comparison:', self.check_compare_eis_only)
        form.addRow('Fit method:', QtWidgets.QLabel(fit_method))
        form.addRow('Constraint mode:', QtWidgets.QLabel(constraint_mode))
        layout.addLayout(form)

        self.table = QtWidgets.QTableWidget(len(parameter_settings), 7)
        self.table.setHorizontalHeaderLabels([
            'Parameter', 'DRT base value', 'Distribution', 'Magnitude',
            'Lower bound', 'Upper bound', 'Perturb',
        ])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        for row, setting in enumerate(parameter_settings):
            name_item = QtWidgets.QTableWidgetItem(setting['key'])
            name_item.setFlags(name_item.flags() & ~QtCore.Qt.ItemIsEditable)
            self.table.setItem(row, 0, name_item)
            for column, key in ((1, 'base_value'), (3, 'magnitude'), (4, 'lower'), (5, 'upper')):
                self.table.setItem(row, column, QtWidgets.QTableWidgetItem(f"{setting[key]:.8g}"))
            combo = QtWidgets.QComboBox()
            combo.addItems(DISTRIBUTIONS)
            combo.setCurrentText(setting['distribution'])
            self.table.setCellWidget(row, 2, combo)
            check = QtWidgets.QCheckBox()
            check.setChecked(bool(setting['enabled']))
            check.setStyleSheet('margin-left:20px;')
            self.table.setCellWidget(row, 6, check)
        layout.addWidget(self.table, 1)

        note = QtWidgets.QLabel(
            'Magnitude: R uses a relative fraction; tau in Log-uniform mode uses log10 decades; '
            'n uses an absolute half-width. Bounds are always enforced.'
        )
        note.setWordWrap(True)
        layout.addWidget(note)
        utility_buttons = QtWidgets.QHBoxLayout()
        reset_button = QtWidgets.QPushButton('Reset to DRT Defaults')
        reset_button.clicked.connect(self.reset_defaults)
        preview_button = QtWidgets.QPushButton('Preview Initial Distributions')
        preview_button.clicked.connect(self.preview_distributions)
        utility_buttons.addWidget(reset_button)
        utility_buttons.addWidget(preview_button)
        utility_buttons.addStretch(1)
        layout.addLayout(utility_buttons)
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Cancel | QtWidgets.QDialogButtonBox.Ok)
        buttons.button(QtWidgets.QDialogButtonBox.Ok).setText('Run Repeatability Test')
        buttons.accepted.connect(self._validate_and_accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _validate_and_accept(self):
        try:
            for setting in self.parameter_settings():
                if not np.isfinite(setting['base_value']):
                    raise ValueError(f"{setting['key']}: base value must be finite")
                if setting['magnitude'] < 0:
                    raise ValueError(f"{setting['key']}: magnitude must be non-negative")
                if setting['lower'] >= setting['upper']:
                    raise ValueError(f"{setting['key']}: lower bound must be smaller than upper bound")
                if not setting['lower'] <= setting['base_value'] <= setting['upper']:
                    raise ValueError(f"{setting['key']}: base value must lie within its bounds")
        except ValueError as exc:
            QtWidgets.QMessageBox.warning(self, 'Invalid repeatability settings', str(exc))
            return
        self.accept()

    def parameter_settings(self):
        values = []
        for row in range(self.table.rowCount()):
            values.append({
                'key': self.table.item(row, 0).text(),
                'base_value': float(self.table.item(row, 1).text()),
                'distribution': self.table.cellWidget(row, 2).currentText(),
                'magnitude': float(self.table.item(row, 3).text()),
                'lower': float(self.table.item(row, 4).text()),
                'upper': float(self.table.item(row, 5).text()),
                'enabled': self.table.cellWidget(row, 6).isChecked(),
            })
        return values

    def reset_defaults(self):
        for row, setting in enumerate(self._settings):
            for column, key in ((1, 'base_value'), (3, 'magnitude'), (4, 'lower'), (5, 'upper')):
                self.table.item(row, column).setText(f"{setting[key]:.8g}")
            self.table.cellWidget(row, 2).setCurrentText(setting['distribution'])
            self.table.cellWidget(row, 6).setChecked(bool(setting['enabled']))

    def preview_distributions(self):
        try:
            settings = self.parameter_settings()
        except ValueError as exc:
            QtWidgets.QMessageBox.warning(self, 'Preview unavailable', str(exc))
            return
        enabled = [item for item in settings if item['enabled'] and item['distribution'] != 'Fixed']
        if not enabled:
            QtWidgets.QMessageBox.information(self, 'Preview', 'No parameter is currently configured for perturbation.')
            return
        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle('Initial-value distribution preview (500 samples)')
        dialog.resize(900, 620)
        preview_layout = QtWidgets.QVBoxLayout(dialog)
        figure = Figure(figsize=(9, 6), tight_layout=True)
        canvas = FigureCanvas(figure)
        preview_layout.addWidget(canvas)
        base = {item['key']: item['base_value'] for item in settings}
        rng = np.random.default_rng(self.spin_seed.value())
        samples = [sample_initial_parameters(base, settings, rng) for _ in range(500)]
        columns = 3
        rows = int(np.ceil(len(enabled) / columns))
        for index, setting in enumerate(enabled, 1):
            ax = figure.add_subplot(rows, columns, index)
            values = [sample[setting['key']] for sample in samples]
            ax.hist(values, bins=20, color='#4C78A8', alpha=0.85)
            ax.axvline(setting['base_value'], color='#E45756', linestyle='--')
            ax.set_title(setting['key'], fontsize=9)
            _format_value_axis(ax, 'x', setting['key'], values)
            ax.grid(True, alpha=0.2)
        close_buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close)
        close_buttons.rejected.connect(dialog.reject)
        preview_layout.addWidget(close_buttons)
        dialog.exec_()

    def configuration(self):
        return {
            'repeat_count': self.spin_runs.value(),
            'random_seed': self.spin_seed.value(),
            'retries': self.spin_retries.value(),
            'test_mode': self.combo_test_mode.currentText(),
            'compare_eis_only': self.check_compare_eis_only.isChecked(),
            'parameter_settings': self.parameter_settings(),
        }


class RepeatabilityResultsDialog(QtWidgets.QDialog):
    def __init__(self, result, export_callback=None, parent=None):
        super().__init__(parent)
        self.result = result
        self.selected_label = result.get('selected_method', 'Selected method')
        self.export_callback = export_callback
        self.setWindowTitle('AutoEIS2ECM v1.3 - Parameter Stability')
        self.resize(1050, 720)
        layout = QtWidgets.QVBoxLayout(self)
        status = 'Cancelled' if result.get('cancelled') else 'Completed'
        self.label_status = QtWidgets.QLabel(
            f"{status} | {result.get('test_mode', 'Initialization Robustness')}: "
            f"selected method {result['successful_runs']}/{result['completed_runs']} successful "
            f"({result['failed_runs']} failed), seed={result['random_seed']}"
        )
        if result.get('baseline_runs'):
            self.label_status.setText(
                self.label_status.text()
                + f" | matched EIS Only {result['baseline_successful_runs']}/{len(result['baseline_runs'])} successful"
            )
        layout.addWidget(self.label_status)

        splitter = QtWidgets.QSplitter(QtCore.Qt.Vertical)
        figure_widget = QtWidgets.QWidget()
        figure_layout = QtWidgets.QVBoxLayout(figure_widget)
        selector_layout = QtWidgets.QHBoxLayout()
        selector_layout.addWidget(QtWidgets.QLabel('Parameter:'))
        self.parameter_combo = QtWidgets.QComboBox()
        self.parameter_combo.addItems([item['parameter'] for item in result['summary']])
        self.parameter_combo.currentTextChanged.connect(self.update_plot)
        selector_layout.addWidget(self.parameter_combo, 1)
        figure_layout.addLayout(selector_layout)
        self.plot_tabs = QtWidgets.QTabWidget()
        self.figure = Figure(figsize=(9, 4), tight_layout=True)
        self.canvas = FigureCanvas(self.figure)
        self.plot_tabs.addTab(self.canvas, 'Parameter distribution')
        self.correlation_figure = Figure(figsize=(9, 4), tight_layout=True)
        self.correlation_canvas = FigureCanvas(self.correlation_figure)
        self.plot_tabs.addTab(self.correlation_canvas, 'Parameter correlation')
        self.quality_figure = Figure(figsize=(9, 4), tight_layout=True)
        self.quality_canvas = FigureCanvas(self.quality_figure)
        self.plot_tabs.addTab(self.quality_canvas, 'Fit quality')
        figure_layout.addWidget(self.plot_tabs)
        splitter.addWidget(figure_widget)

        table_groups = [(self.selected_label, result['summary'])]
        if result.get('baseline_summary'):
            table_groups.append(('EIS Only', result['baseline_summary']))
        table_rows = [(method, item) for method, items in table_groups for item in items]
        self.table = QtWidgets.QTableWidget(len(table_rows), 8)
        self.table.setHorizontalHeaderLabels([
            'Method', 'Parameter', 'N', 'Mean ± SD', 'Median [P5, P95]', 'CV (%)', 'Unit', 'Stability'
        ])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        for row, (method, item) in enumerate(table_rows):
            values = [
                method, item['parameter'], item['count'], item['mean_pm_sd'],
                f"{item['median']:.6g} [{item['q05']:.4g}, {item['q95']:.4g}]",
                f"{item['cv_percent']:.3g}", item['unit'], item['stability'],
            ]
            for column, value in enumerate(values):
                table_item = QtWidgets.QTableWidgetItem(str(value))
                if column == 7 and value == 'Unstable':
                    table_item.setBackground(QtCore.Qt.red)
                self.table.setItem(row, column, table_item)
        splitter.addWidget(self.table)
        splitter.setSizes([430, 260])
        layout.addWidget(splitter, 1)

        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close)
        if export_callback:
            export_button = buttons.addButton('Export ZIP Package', QtWidgets.QDialogButtonBox.ActionRole)
            export_button.clicked.connect(export_callback)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.update_plot(self.parameter_combo.currentText())
        self.update_overview_plots()

    def update_plot(self, parameter):
        self.figure.clear()
        if not parameter:
            self.canvas.draw_idle()
            return
        values = np.asarray([
            run.get('fit_params', {}).get(parameter, np.nan)
            for run in self.result['runs'] if run.get('success')
        ], dtype=float)
        values = values[np.isfinite(values)]
        baseline_values = np.asarray([
            run.get('fit_params', {}).get(parameter, np.nan)
            for run in self.result.get('baseline_runs', []) if run.get('success')
        ], dtype=float)
        baseline_values = baseline_values[np.isfinite(baseline_values)]
        summary = next(item for item in self.result['summary'] if item['parameter'] == parameter)
        ax_hist = self.figure.add_subplot(121)
        ax_box = self.figure.add_subplot(122)
        combined_values = np.concatenate([values, baseline_values]) if baseline_values.size else values
        bin_count = min(15, max(5, int(np.sqrt(max(combined_values.size, 1)))))
        bins = np.histogram_bin_edges(combined_values, bins=bin_count)
        ax_hist.hist(values, bins=bins, color='#4C78A8', alpha=0.65, edgecolor='white', label=self.selected_label)
        if baseline_values.size:
            ax_hist.hist(
                baseline_values, bins=bins, color='#F58518', alpha=0.45,
                edgecolor='white', label='Matched EIS Only'
            )
        if np.isfinite(summary['reference']):
            ax_hist.axvline(summary['reference'], color='#E45756', linestyle='--', label='Main ECM fit')
        ax_hist.axvline(summary['median'], color='#54A24B', linestyle='-', label='Repeat median')
        ax_hist.set_title(f'{parameter} distribution')
        exponent = _format_value_axis(ax_hist, 'x', parameter, values)
        ax_hist.set_ylabel('Count')
        ax_hist.grid(True, alpha=0.25)
        ax_hist.legend(fontsize=8)
        box_values = [values]
        box_labels = ['Selected']
        if baseline_values.size:
            box_values.append(baseline_values)
            box_labels.append('EIS Only')
        ax_box.boxplot(box_values, vert=True, showmeans=True, labels=box_labels)
        ax_box.set_title(f"{summary['stability']} | CV={summary['cv_percent']:.2f}%")
        _format_value_axis(ax_box, 'y', parameter, values, exponent=exponent)
        ax_box.grid(True, axis='y', alpha=0.25)
        self.canvas.draw_idle()

    def update_overview_plots(self):
        successful = [run for run in self.result['runs'] if run.get('success')]
        baseline_successful = [run for run in self.result.get('baseline_runs', []) if run.get('success')]
        parameters = [item['parameter'] for item in self.result['summary']]
        self.correlation_figure.clear()
        ax_corr = self.correlation_figure.add_subplot(111)
        matrix = np.asarray([[run.get('fit_params', {}).get(key, np.nan) for key in parameters] for run in successful], dtype=float)
        if matrix.shape[0] >= 2 and matrix.shape[1] >= 2:
            with np.errstate(divide='ignore', invalid='ignore'):
                corr = np.corrcoef(matrix, rowvar=False)
            corr = np.nan_to_num(corr, nan=0.0)
            np.fill_diagonal(corr, 1.0)
            image = ax_corr.imshow(corr, vmin=-1, vmax=1, cmap='coolwarm')
            ax_corr.set_xticks(range(len(parameters)), parameters, rotation=45, ha='right', fontsize=8)
            ax_corr.set_yticks(range(len(parameters)), parameters, fontsize=8)
            ax_corr.set_title('Fitted-parameter correlation')
            self.correlation_figure.colorbar(image, ax=ax_corr, fraction=0.046)
        else:
            ax_corr.text(0.5, 0.5, 'At least two successful runs and two parameters are required.', ha='center', va='center')
            ax_corr.axis('off')
        self.correlation_canvas.draw_idle()

        self.quality_figure.clear()
        ax_rmse = self.quality_figure.add_subplot(131)
        ax_shape = self.quality_figure.add_subplot(132)
        ax_time = self.quality_figure.add_subplot(133)
        rmse = np.asarray([run.get('rmse', np.nan) for run in successful], dtype=float)
        rmse = rmse[np.isfinite(rmse)]
        elapsed = np.asarray([run.get('elapsed_s', np.nan) for run in successful], dtype=float)
        elapsed = elapsed[np.isfinite(elapsed)]
        shape_error = np.asarray([run.get('drt_shape_error', np.nan) for run in successful], dtype=float)
        shape_error = shape_error[np.isfinite(shape_error)]
        baseline_rmse = np.asarray([run.get('rmse', np.nan) for run in baseline_successful], dtype=float)
        baseline_rmse = baseline_rmse[np.isfinite(baseline_rmse)]
        baseline_shape = np.asarray([run.get('drt_shape_error', np.nan) for run in baseline_successful], dtype=float)
        baseline_shape = baseline_shape[np.isfinite(baseline_shape)]
        combined_rmse = np.concatenate([rmse, baseline_rmse]) if baseline_rmse.size else rmse
        combined_shape = np.concatenate([shape_error, baseline_shape]) if baseline_shape.size else shape_error
        rmse_bins = np.histogram_bin_edges(
            combined_rmse, bins=min(15, max(5, int(np.sqrt(max(combined_rmse.size, 1)))))
        ) if combined_rmse.size else 5
        shape_bins = np.histogram_bin_edges(
            combined_shape, bins=min(15, max(5, int(np.sqrt(max(combined_shape.size, 1)))))
        ) if combined_shape.size else 5
        if rmse.size:
            ax_rmse.hist(rmse, bins=rmse_bins, color='#4C78A8', alpha=0.65, label='Selected')
        if baseline_rmse.size:
            ax_rmse.hist(baseline_rmse, bins=rmse_bins, color='#F58518', alpha=0.45, label='EIS Only')
        ax_rmse.set_title('RMSE distribution')
        _format_value_axis(ax_rmse, 'x', 'RMSE (Ohm.cm2)', rmse)
        ax_rmse.set_ylabel('Count')
        if shape_error.size:
            ax_shape.hist(
                shape_error, bins=shape_bins,
                color='#54A24B', alpha=0.85
            )
        if baseline_shape.size:
            ax_shape.hist(
                baseline_shape, bins=shape_bins,
                color='#E45756', alpha=0.45
            )
        ax_shape.set_title('DRT shape-error distribution')
        _format_value_axis(ax_shape, 'x', 'Normalized DRT shape error', shape_error)
        ax_shape.set_ylabel('Count')
        if elapsed.size:
            ax_time.plot(np.arange(1, elapsed.size + 1), elapsed, 'o-', color='#72B7B2', markersize=4)
        ax_time.set_title('Run time by successful fit')
        ax_time.set_xlabel('Successful run index')
        _format_value_axis(ax_time, 'y', 'Elapsed time (s)', elapsed)
        for axis in (ax_rmse, ax_shape, ax_time):
            axis.grid(True, alpha=0.25)
        if baseline_rmse.size:
            ax_rmse.legend(fontsize=7)
        self.quality_canvas.draw_idle()
