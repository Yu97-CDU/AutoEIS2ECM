import sys
import csv
import numpy as np
from scipy.signal import find_peaks
from scipy.integrate import simpson
from scipy.optimize import least_squares, differential_evolution # <--- 引入两种算法

# 强制设定 Matplotlib 后端，防止 Anaconda 内部的 GUI 冲突
import matplotlib
matplotlib.use('Qt5Agg')
import matplotlib.pyplot as plt

from PyQt5 import QtWidgets, QtCore, QtGui
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qt5agg import NavigationToolbar2QT as NavigationToolbar

# 导入 pyDRTtools 核心模块 含.cm^2
from pyDRTtools import runs

# 使用安全的英文字体
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial']
plt.rcParams['axes.unicode_minus'] = False  

# ================= 辅助函数：峰值提取 =================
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
    kept_cap, Rp_cap, n_cap, bounds_cap = get_peak_features(tau, gamma_cap, peaks_cap, max_peaks=7)
    
    if max_ind_peaks > 0:
        gamma_ind = np.maximum(0, -gamma) 
        prom_ind = max(prominence_threshold * np.max(gamma_ind), noise_floor) if np.max(gamma_ind) > 0 else noise_floor
        peaks_ind, _ = find_peaks(gamma_ind, prominence=prom_ind, distance=3)
        kept_ind, Rp_ind, n_ind, bounds_ind = get_peak_features(tau, gamma_ind, peaks_ind, max_peaks=max_ind_peaks)
    else:
        kept_ind, Rp_ind, n_ind, bounds_ind = [], [], [], []
        
    results = {
        'R_ohm': R_ohm, 'L': L,
        'num_cap': len(kept_cap), 'num_ind': len(kept_ind),
        'cap_peaks': kept_cap, 'ind_peaks': kept_ind,
        'cap_bounds': bounds_cap, 'ind_bounds': bounds_ind,
        'error': None
    }
    
    # 修复了 NumPy 数组判空的报错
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

# ================= 辅助函数：CNLS 拟合方程与误差 =================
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

# 目标函数 1：给 CNLS (least_squares) 使用，返回数组
def residuals(p, freqs, Z_exp, induct_used, num_cap, num_ind):
    Z_model = calc_Z_model(p, freqs, induct_used, num_cap, num_ind)
    weight = np.sqrt(np.abs(Z_exp)) # 使用平方根权重
    err_re = (Z_model.real - Z_exp.real) / weight
    err_im = (Z_model.imag - Z_exp.imag) / weight
    return np.concatenate((err_re, err_im))

# 目标函数 2：给 DE (differential_evolution) 使用，返回标量
def objective_func_de(p, freqs, Z_exp, induct_used, num_cap, num_ind):
    Z_model = calc_Z_model(p, freqs, induct_used, num_cap, num_ind)
    weight = np.sqrt(np.abs(Z_exp))
    err_re = (Z_model.real - Z_exp.real) / weight
    err_im = (Z_model.imag - Z_exp.imag) / weight
    return np.sum(err_re**2 + err_im**2)

def calculate_error_metrics(Z_mod, Z_exp):
    """计算 RMSE 和相对百分比误差"""
    N = len(Z_exp)
    rmse = np.sqrt(np.sum(np.abs(Z_mod - Z_exp)**2) / N)
    abs_Z = np.abs(Z_exp)
    err_re_pct = (Z_mod.real - Z_exp.real) / abs_Z * 100
    err_im_pct = (Z_mod.imag - Z_exp.imag) / abs_Z * 100
    
    metrics = {
        'rmse': rmse,
        'mean_err_re': np.mean(np.abs(err_re_pct)),
        'mean_err_im': np.mean(np.abs(err_im_pct)),
        'err_re_array': err_re_pct,
        'err_im_array': err_im_pct
    }
    return metrics

# ================= 主 GUI 类 =================
class AdvancedDRTGUI(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("AutoDRT-ECM: Hybrid E-DRT & Identification Analyzer")
        self.resize(1200, 850) 
        self.eis_data = None
        self.extracted_params = None 
        self.cnls_params = None 
        self.error_metrics_drt = None
        self.error_metrics_cnls = None
        self.cnls_valid_mask = None 
        self.initUI()

    def initUI(self):
        central_widget = QtWidgets.QWidget()
        self.setCentralWidget(central_widget)
        main_layout = QtWidgets.QHBoxLayout(central_widget)

        control_panel = QtWidgets.QVBoxLayout()
        control_panel.setContentsMargins(0, 0, 10, 0)
        
        self.btn_import = QtWidgets.QPushButton("1. Import EIS Data (.csv/.txt)")
        self.btn_import.clicked.connect(self.import_data)
        self.btn_import.setMinimumHeight(40)
        
        param_group = QtWidgets.QGroupBox("DRT & ECM Settings")
        param_layout = QtWidgets.QFormLayout()
        
        self.cb_induct = QtWidgets.QComboBox()
        self.cb_induct.addItems(["L = 0 (Exclude High-Freq L)", "Include High-Freq L"])
        self.cb_induct.setCurrentIndex(1)
        
        self.cb_reg = QtWidgets.QComboBox()
        self.cb_reg.addItems(["GCV", "mGCV", "rGCV", "LC", "Custom"])
        self.cb_reg.currentTextChanged.connect(self.toggle_lambda_input)
        
        self.line_lambda = QtWidgets.QLineEdit("1e-3")
        self.line_lambda.setEnabled(False) 
        self.line_lambda.setToolTip("选择 Custom 时可手动输入；其他模式将显示自动寻优结果")
        
        # ----------------- 新增：参数辨识方法选择下拉框 -----------------
        self.cb_fit_method = QtWidgets.QComboBox()
        self.cb_fit_method.addItems(["CNLS (Fast, for Pure Capacitive)", "DE (Global, for Inductive Data)"])
        self.cb_fit_method.setToolTip("纯容性圆弧选 CNLS 极速计算；含第四象限感性迟滞选 DE 防止越界")
        # -------------------------------------------------------------

        self.line_prominence = QtWidgets.QLineEdit("0.05")
        self.line_prominence.setToolTip("输入峰值灵敏度 (例如: 0.05)")

        # ================= 新增：降采样加速选项 =================
        self.cb_downsample = QtWidgets.QComboBox()
        self.cb_downsample.addItems(["Use All Data", "Max 50 Points (Fast)", "Max 30 Points (Ultra Fast)"])
        self.cb_downsample.setCurrentIndex(1) # 默认启用 100 个点的降采样加速
        self.cb_downsample.setToolTip("从大数据中均匀抽取代表性点进行拟合，可使 DE 算法加速 5-10 倍")
        # =======================================================
        
        self.spin_ind_peaks = QtWidgets.QSpinBox()
        self.spin_ind_peaks.setRange(0, 2)
        self.spin_ind_peaks.setValue(0)
        
        param_layout.addRow("Inductance:", self.cb_induct)
        param_layout.addRow("Reg Method:", self.cb_reg)
        param_layout.addRow("Custom \u03BB:", self.line_lambda)
        param_layout.addRow("Fit Method:", self.cb_fit_method) # 插入到界面中
        param_layout.addRow("Fit Points:", self.cb_downsample) # <--- 新增这行，将其放到界面上
        param_layout.addRow("Peak Sensit:", self.line_prominence)
        param_layout.addRow("Max Ind. Peaks:", self.spin_ind_peaks)
        param_group.setLayout(param_layout)
        
        self.btn_run_drt = QtWidgets.QPushButton("2. Compute E-DRT & Get Priors")
        self.btn_run_drt.clicked.connect(self.run_drt_analysis)
        self.btn_run_drt.setMinimumHeight(40)
        self.btn_run_drt.setEnabled(False)

        # 按钮名字变得更加通用
        self.btn_run_cnls = QtWidgets.QPushButton("3. Run Exact ECM Fitting")
        self.btn_run_cnls.clicked.connect(self.run_cnls_fitting)
        self.btn_run_cnls.setMinimumHeight(40)
        self.btn_run_cnls.setStyleSheet("background-color: #d4edda;")
        self.btn_run_cnls.setEnabled(False)

        self.btn_export = QtWidgets.QPushButton("4. Export Results (.csv)")
        self.btn_export.clicked.connect(self.export_csv)
        self.btn_export.setMinimumHeight(40)
        self.btn_export.setEnabled(False)
        
        self.text_output = QtWidgets.QTextEdit()
        self.text_output.setReadOnly(True)
        self.text_output.setFont(QtGui.QFont("Consolas", 10))
        self.text_output.setMaximumHeight(230)
        
        control_panel.addWidget(self.btn_import)
        control_panel.addWidget(param_group)
        control_panel.addWidget(self.btn_run_drt)
        control_panel.addWidget(self.btn_run_cnls)
        control_panel.addWidget(self.btn_export)
        control_panel.addWidget(QtWidgets.QLabel("<b>ECM Parsed Results & Error Metrics:</b>"))
        control_panel.addWidget(self.text_output)

        control_panel.addWidget(QtWidgets.QLabel("<b>Equivalent Circuit Model (ECM):</b>"))
        self.fig_ecm = plt.figure(figsize=(4, 2))
        self.canvas_ecm = FigureCanvas(self.fig_ecm)
        self.canvas_ecm.setFixedHeight(160)
        self.ax_ecm = self.fig_ecm.add_subplot(111)
        self.ax_ecm.axis('off')
        control_panel.addWidget(self.canvas_ecm)
        
        plot_panel = QtWidgets.QVBoxLayout()
        self.figure = plt.figure(figsize=(9, 10))
        self.canvas = FigureCanvas(self.figure)
        self.toolbar = NavigationToolbar(self.canvas, self)
        
        self.ax_eis = self.figure.add_subplot(211)
        self.ax_drt = self.figure.add_subplot(212)
        
        self.figure.subplots_adjust(left=0.12, right=0.95, top=0.92, bottom=0.10, hspace=0.35)
        
        self.ax_eis.set_title("Nyquist Plot", fontsize=11, loc='left', color='#333333')
        self.ax_eis.set_xlabel(r'$Z^{\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.grid(True, linestyle='--', alpha=0.6)
        
        self.ax_drt.set_title("DRT Curve", fontsize=11, loc='left', color='#333333')
        self.ax_drt.set_xlabel(r'$\tau / \rm s$')
        self.ax_drt.set_ylabel(r'$\gamma(\tau) / \Omega\cdot{rm cm}^2$')
        self.ax_drt.grid(True, linestyle='--', alpha=0.6)
        
        plot_panel.addWidget(self.toolbar)
        plot_panel.addWidget(self.canvas)

        main_layout.addLayout(control_panel, stretch=1)
        main_layout.addLayout(plot_panel, stretch=2)

    def toggle_lambda_input(self, text):
        self.line_lambda.setEnabled(text == "Custom")

    def import_data(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Select EIS Data File", "", "Data Files (*.csv *.txt)")
        if path:
            try:
                self.eis_data = runs.EIS_object.from_file(path)
                self.text_output.setText(f"Loaded: {path.split('/')[-1]}\nFreq range: {np.max(self.eis_data.freq):.1f} Hz ~ {np.min(self.eis_data.freq):.3f} Hz")
                self.btn_run_drt.setEnabled(True)
                self.btn_run_cnls.setEnabled(False)
                self.btn_export.setEnabled(False)
                self.cnls_params = None
                self.error_metrics_drt = None
                self.error_metrics_cnls = None
                
                self.ax_eis.clear()
                self.ax_drt.clear()
                self.ax_ecm.clear()
                self.ax_ecm.axis('off')
                self.canvas_ecm.draw()
                
                self.ax_eis.plot(self.eis_data.Z_prime_0, -self.eis_data.Z_double_prime_0, 'o', mfc='none', mec='blue', label='Raw Data')
                self.ax_eis.set_title("Nyquist Plot", fontsize=11, loc='left', color='#333333')
                self.ax_eis.set_xlabel(r'$Z^{\prime} / \Omega\cdot{\rm cm}^2$')
                self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
                self.ax_eis.axis('equal')
                self.ax_eis.grid(True, linestyle='--', alpha=0.6)
                self.canvas.draw()
            except Exception as e:
                self.text_output.setText(f"Import failed: {str(e)}")

    def run_drt_analysis(self):
        if not self.eis_data: return
        self.text_output.setText("Computing E-DRT Matrix inversion...\n")
        QtWidgets.QApplication.processEvents()
        
        try:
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
            self.eis_data.allow_edrt = (max_ind > 0)
            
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
            self.btn_export.setEnabled(True)
            self.cnls_params = None 
            self.error_metrics_cnls = None
            
            params = self.extracted_params
            
            # 智能抓取并回填最优 Lambda
            if hasattr(self.eis_data, 'lambda_0'):
                lam_val = float(np.atleast_1d(self.eis_data.lambda_0)[0])
            elif hasattr(self.eis_data, 'out_dict_comb') and 'lambda_0' in self.eis_data.out_dict_comb:
                lam_val = float(np.atleast_1d(self.eis_data.out_dict_comb['lambda_0'])[0])
            else:
                lam_val = float(np.atleast_1d(self.eis_data.lambda_value)[0])
                
            if self.cb_reg.currentText() != "Custom":
                self.line_lambda.setText(f"{lam_val:.3e}")
            
            r_ohm_val = float(np.atleast_1d(params['R_ohm'])[0])
            l_val = float(np.atleast_1d(params['L'])[0])
            
            Z_drt_mod = self.eis_data.mu_Z_re + 1j * self.eis_data.mu_Z_im
            self.error_metrics_drt = calculate_error_metrics(Z_drt_mod, self.eis_data.Z_exp)
            
            out_str = f"========= STEP 1: E-DRT Priors (λ={lam_val:.2e}) =========\n"
            out_str += f"R_ohm = {r_ohm_val:.6e} Ohm.cm2\n"
            if self.induct_used_val: out_str += f"L_hf  = {l_val:.6e} H.cm2\n"
            out_str += "-"*48 + "\n"
            
            for i in range(params['num_cap']):
                out_str += f"[C-Peak {i+1}] R={params[f'R_cap{i+1}']:.2e} | n={params[f'n_cap{i+1}']:.2f} | f={1/(2*np.pi*params[f'tau_cap{i+1}']):.2f}Hz\n"
            for i in range(params['num_ind']):
                out_str += f"[I-Peak {i+1}] R={params[f'R_ind{i+1}']:.2e} | n={params[f'n_ind{i+1}']:.2f} | f={1/(2*np.pi*params[f'tau_ind{i+1}']):.2f}Hz\n"
            
            out_str += "-"*48 + "\n"
            out_str += f"[E-DRT Error] RMSE = {self.error_metrics_drt['rmse']:.4e} Ohm.cm2\n"
            out_str += f"              Mean Err (Z', Z'') = {self.error_metrics_drt['mean_err_re']:.2f}%, {self.error_metrics_drt['mean_err_im']:.2f}%\n"
            out_str += "\n💡 Priors ready. Select Fitting Method and Click Run.\n"
            
            self.text_output.setText(out_str)
            self.update_plots(show_cnls=False)
            self.draw_ecm_diagram()

        except Exception as e:
            self.text_output.append(f"\nRuntime Error: {str(e)}")

    def run_cnls_fitting(self):
        if not self.extracted_params: return
        
        fit_method = self.cb_fit_method.currentText()
        if "CNLS" in fit_method:
            self.text_output.append("\nStarting Fast CNLS Optimization...\n")
        else:
            self.text_output.append("\nStarting Global DE Optimization (Takes ~3s)...\n")
        QtWidgets.QApplication.processEvents()
        
        try:
            params = self.extracted_params
            num_cap = params['num_cap']
            num_ind = params['num_ind']
            
            eq_parts = ["R_ohm"]
            if self.induct_used_val: eq_parts.append("L")
            for i in range(num_cap): eq_parts.append(f"ZARC_C{i+1}")
            for i in range(num_ind): eq_parts.append(f"ZARC_I{i+1}")
            model_equation = " + ".join(eq_parts)
            
            freqs_all = self.eis_data.freq
            Z_exp_all = self.eis_data.Z_exp
            self.cnls_valid_mask = np.ones(len(freqs_all), dtype=bool)
            
            if not self.induct_used_val:
                for i in range(len(freqs_all)):
                    if Z_exp_all[i].imag <= 0:
                        self.cnls_valid_mask[:i] = False
                        break
            
            freqs_fit = freqs_all[self.cnls_valid_mask]
            Z_exp_fit = Z_exp_all[self.cnls_valid_mask]
            
            # ================= 新增：执行降采样逻辑 =================
            ds_idx = self.cb_downsample.currentIndex()
            target_pts = 0
            if ds_idx == 1: target_pts = 50
            elif ds_idx == 2: target_pts = 30
            
            # 如果设定了最大点数，且当前数据点确实超过了设定值，则进行均匀等距抽样
            if target_pts > 0 and len(freqs_fit) > target_pts:
                # np.linspace 生成均匀分布的索引，保证抽取出的数据能描绘完整的圆弧形状
                indices = np.linspace(0, len(freqs_fit) - 1, target_pts, dtype=int)
                f_fit_subset = freqs_fit[indices]
                Z_fit_subset = Z_exp_fit[indices]
                self.text_output.append(f">> Downsampled from {len(freqs_fit)} to {target_pts} points for speed.\n")
                QtWidgets.QApplication.processEvents()
            else:
                f_fit_subset = freqs_fit
                Z_fit_subset = Z_exp_fit
            # ==========================================================

            # --- 统一装配边界条件 ---
            p0, b_low, b_high = [], [], []
            
            # 1. R_ohm
            r_ohm_guess = max(0.0, float(np.atleast_1d(params['R_ohm'])[0]))
            p0.append(r_ohm_guess)
            b_low.append(max(0.0, r_ohm_guess - 1e-4))
            b_high.append(r_ohm_guess + 1e-4)
            
            # 2. L
            if self.induct_used_val:
                L_guess = max(0.0, float(np.atleast_1d(params['L'])[0]))
                p0.append(L_guess)
                b_low.append(0.0)
                b_high.append(max(1e-6, L_guess * 10.0))
                
            # 3. C-Peaks
            for i in range(num_cap):
                R_guess = max(0.0, params[f'R_cap{i+1}'])
                tau_guess = max(1e-12, params[f'tau_cap{i+1}'])
                n_guess = np.clip(params[f'n_cap{i+1}'], 0.3, 1.0)
                
                p0.extend([R_guess, tau_guess, n_guess])
                b_low.extend([0.0, tau_guess * 0.05, 0.3])
                b_high.extend([max(1e-6, R_guess * 5.0), tau_guess * 20.0, 1.0])
                
            # 4. I-Peaks
            for i in range(num_ind):
                r_dr_guess = params[f'R_ind{i+1}']
                tau_dr_guess = params[f'tau_ind{i+1}']
                
                r_guess_safe = min(-1e-6, r_dr_guess)
                r_lower = r_guess_safe * 5.0  
                r_upper = r_guess_safe * 0.2  
                
                tau_guess_safe = max(1e-6, tau_dr_guess)
                tau_lower = tau_guess_safe * 0.1
                tau_upper = tau_guess_safe * 10.0
                
                n_lower_safe = 0.75
                n_guess_safe = np.clip(params[f'n_ind{i+1}'], n_lower_safe, 1.0)
                
                p0.extend([r_guess_safe, tau_guess_safe, n_guess_safe])
                b_low.extend([r_lower, tau_lower, n_lower_safe])
                b_high.extend([r_upper, tau_upper, 1.0])

            # --- 双算法分支执行 ---
            p0 = np.clip(p0, b_low, b_high) # 仅给 CNLS 提供合法的初值起点
            
            if "CNLS" in fit_method:
                res = least_squares(
                    residuals, p0, bounds=(b_low, b_high),
                    # args=(freqs_fit, Z_exp_fit, self.induct_used_val, num_cap, num_ind),
                    # 【修改这里】：将 freqs_fit 换成 f_fit_subset，Z_exp_fit 换成 Z_fit_subset
                    args=(f_fit_subset, Z_fit_subset, self.induct_used_val, num_cap, num_ind),
                    loss='soft_l1', max_nfev=2000
                )
                p_opt = res.x
            else:
                # DE 全局优化
                bounds_de = list(zip(b_low, b_high))
                res = differential_evolution(
                    objective_func_de, bounds=bounds_de,
                    # args=(freqs_fit, Z_exp_fit, self.induct_used_val, num_cap, num_ind),
                    # 【修改这里】：同样换成 f_fit_subset 和 Z_fit_subset
                    args=(f_fit_subset, Z_fit_subset, self.induct_used_val, num_cap, num_ind),
                    strategy='best1bin', maxiter=800, popsize=15, tol=1e-4,
                    mutation=(0.5, 1.0), recombination=0.7, workers=1, seed=42
                )
                p_opt = res.x
            
            # --- 结果组装与展示 ---
            self.cnls_params = {
                'R_ohm': p_opt[0],
                'L': p_opt[1] if self.induct_used_val else 0,
                'num_cap': num_cap,
                'num_ind': num_ind
            }
            
            Z_cnls_full = calc_Z_model(p_opt, freqs_all, self.induct_used_val, num_cap, num_ind)
            Z_cnls_full[~self.cnls_valid_mask] = complex(np.nan, np.nan)
            self.Z_cnls_fit = Z_cnls_full
            
            Z_cnls_valid = calc_Z_model(p_opt, freqs_fit, self.induct_used_val, num_cap, num_ind)
            metrics_valid = calculate_error_metrics(Z_cnls_valid, Z_exp_fit)
            
            err_re_full = np.full(len(freqs_all), np.nan)
            err_im_full = np.full(len(freqs_all), np.nan)
            err_re_full[self.cnls_valid_mask] = metrics_valid['err_re_array']
            err_im_full[self.cnls_valid_mask] = metrics_valid['err_im_array']
            
            self.error_metrics_cnls = {
                'rmse': metrics_valid['rmse'],
                'mean_err_re': metrics_valid['mean_err_re'],
                'mean_err_im': metrics_valid['mean_err_im'],
                'err_re_array': err_re_full,
                'err_im_array': err_im_full
            }
            
            offset = 2 if self.induct_used_val else 1
            out_str = "========= STEP 2: Exact ECM Results =========\n"
            out_str += f"Model Assembled: Z = {model_equation}\n"
            if not self.induct_used_val: out_str += "* Note: High-frequency inductive data excluded.\n"
            out_str += "-"*48 + "\n"
            out_str += f"R_ohm = {self.cnls_params['R_ohm']:.6e} Ohm.cm2\n"
            if self.induct_used_val: out_str += f"L_hf  = {self.cnls_params['L']:.6e} H.cm2\n"
            out_str += "-"*48 + "\n"
            
            # ✅ 修改为：
            for i in range(num_cap):
                R, tau, n = p_opt[offset:offset+3]
                self.cnls_params[f'R_cap{i+1}'] = R
                self.cnls_params[f'tau_cap{i+1}'] = tau
                self.cnls_params[f'n_cap{i+1}'] = n
                out_str += f"[{fit_method[:4]} C-Peak {i+1}] R={R:.2e} | n={n:.3f} | f={1/(2*np.pi*tau):.2f}Hz\n"
                offset += 3
                
            for i in range(num_ind):
                R, tau, n = p_opt[offset:offset+3]
                self.cnls_params[f'R_ind{i+1}'] = R
                self.cnls_params[f'tau_ind{i+1}'] = tau
                self.cnls_params[f'n_ind{i+1}'] = n
                out_str += f"[{fit_method[:4]} I-Peak {i+1}] R={R:.2e} | n={n:.3f} | f={1/(2*np.pi*tau):.2f}Hz\n"
                offset += 3
                
            out_str += "\n========= STEP 3: Error & Validation =========\n"
            out_str += f"Global RMSE           = {self.error_metrics_cnls['rmse']:.4e} Ohm.cm2\n"
            out_str += f"Mean Rel. Error Z'    = {self.error_metrics_cnls['mean_err_re']:.3f}%\n"
            out_str += f"Mean Rel. Error Z''   = {self.error_metrics_cnls['mean_err_im']:.3f}%\n"
            
            self.text_output.append(out_str)
            self.update_plots(show_cnls=True)
            self.draw_ecm_diagram()

        except Exception as e:
            self.text_output.append(f"\nFitting Runtime Error: {str(e)}")

    def update_plots(self, show_cnls=False):
        self.ax_eis.clear()
        self.ax_drt.clear()
        
        self.ax_eis.grid(True, linestyle='--', alpha=0.6)
        self.ax_drt.grid(True, linestyle='--', alpha=0.6)
        
        self.ax_eis.plot(self.eis_data.Z_prime_0, -self.eis_data.Z_double_prime_0, 'o', mfc='none', mec='blue', alpha=0.6, label='Raw Data')
        self.ax_eis.plot(self.eis_data.mu_Z_re, -self.eis_data.mu_Z_im, 'k-', linewidth=1.5, label='E-DRT Pre-fit')
        if show_cnls and hasattr(self, 'Z_cnls_fit'):
            self.ax_eis.plot(self.Z_cnls_fit.real, -self.Z_cnls_fit.imag, 'r--', linewidth=2.5, label='ECM Exact Fit')
        self.ax_eis.set_ylabel(r'$-Z^{\prime\prime} / \Omega\cdot{\rm cm}^2$')
        self.ax_eis.axis('equal')
        self.ax_eis.legend(frameon=False)

        tau = self.eis_data.out_tau_vec
        gamma = self.eis_data.gamma
        params = self.extracted_params
        
        self.ax_drt.plot(tau, gamma, 'k-', linewidth=1.5, zorder=3)
        self.ax_drt.axhline(0, color='grey', linestyle='--', linewidth=1.5)
        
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

        gamma_max = np.max(gamma)
        gamma_min = np.min(gamma)
        y_range = gamma_max - gamma_min
        
        if y_range == 0:
            y_range = 1e-4
            
        self.ax_drt.set_ylim(gamma_min - 0.2 * y_range, gamma_max + 0.2 * y_range)

        self.ax_drt.set_xscale('log')
        self.ax_drt.set_xlabel(r'$\tau / \rm s$')
        self.ax_drt.set_ylabel(r'$\gamma(\tau) / \Omega\cdot{\rm cm}^2$')
        
        self.canvas.draw()

    def draw_ecm_diagram(self):
        """根据提取的参数数量，动态拼接绘制等效电路图"""
        self.ax_ecm.clear()
        self.ax_ecm.axis('off')
        
        # 优先使用优化后的参数，没有则用提取出的初始参数
        params = self.cnls_params if self.cnls_params else self.extracted_params
        if not params:
            self.canvas_ecm.draw()
            return
            
        x, y = 0, 0
        w_elem = 1.0 
        gap = 0.5    
        
        # 1. 起始端子
        self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
        self.ax_ecm.plot(x, y, 'ko', mfc='w', markersize=6)
        x += gap
        
        # 2. 高频电感 L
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
            
        # 3. 欧姆内阻 R_ohm
        rx = np.linspace(x, x+w_elem, 7)
        ry = np.array([y, y+0.2, y-0.2, y+0.2, y-0.2, y+0.2, y])
        self.ax_ecm.plot(rx, ry, 'k-', lw=2)
        self.ax_ecm.text(x + w_elem/2, y + 0.35, "$R_{ohm}$", ha='center', va='bottom', fontsize=11)
        x += w_elem
        self.ax_ecm.plot([x, x+gap], [y, y], 'k-', lw=2)
        x += gap
        
        # ================= 绘制 CPE (<< 形状) 的辅助函数 =================
        def draw_cpe_symbol(ax, center_x, center_y, color='k'):
            ax.plot([center_x-0.1, center_x-0.25], [center_y+0.2, center_y], color=color, lw=2)
            ax.plot([center_x-0.1, center_x-0.25], [center_y-0.2, center_y], color=color, lw=2)
            ax.plot([center_x+0.15, center_x], [center_y+0.2, center_y], color=color, lw=2)
            ax.plot([center_x+0.15, center_x], [center_y-0.2, center_y], color=color, lw=2)
        # ===============================================================

        # 4. 容性极大值点回路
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
            
        # 5. 感性极小值点回路
        num_ind = params.get('num_ind', 0)
        for i in range(num_ind):
            ind_color = '#d62728' # 高级砖红色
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

        # 6. 结束端子
        self.ax_ecm.plot(x, y, 'ko', mfc='w', markersize=6)
        
        self.ax_ecm.set_xlim(-0.5, x + 0.5)
        self.ax_ecm.set_ylim(-1.0, 1.0)
        self.ax_ecm.set_aspect('equal', adjustable='box') # 消除警告
        
        self.canvas_ecm.draw()

    def export_csv(self):
        if not self.cnls_params or not self.eis_data: return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save Comprehensive Results", "EIS_Fit_Full_Results.csv", "CSV Files (*.csv)")
        
        if path:
            params = self.extracted_params
            try:
                lam_val = float(np.atleast_1d(self.eis_data.lambda_value)[0])
                
                with open(path, mode='w', newline='', encoding='utf-8') as file:
                    writer = csv.writer(file)
                    
                    writer.writerow(["### SECTION 1: ECM PARAMETERS (DRT PRIORS vs FIT) ###"])
                    writer.writerow([f"Lambda:", lam_val])
                    
                    cp = self.cnls_params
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
                        
                    writer.writerow(["### SECTION 1.5: ERROR METRICS ###"])
                    if self.error_metrics_drt:
                        writer.writerow(["E-DRT RMSE (Ohm.cm2)", self.error_metrics_drt['rmse']])
                    if self.error_metrics_cnls:
                        writer.writerow(["Fitting RMSE (Ohm.cm2)", self.error_metrics_cnls['rmse']])
                    writer.writerow([])
                    
                    writer.writerow(["### SECTION 2: EIS CURVES & RESIDUALS ###"])
                    headers = [
                        "Freq_exp (Hz)", "Z_Re_exp (Ohm.cm2)", "Z_Im_exp (Ohm.cm2)", 
                        "Z_Re_DRT_fit (Ohm.cm2)", "Z_Im_DRT_fit (Ohm.cm2)",
                        "Err_Re_DRT (%)", "Err_Im_DRT (%)",
                        "Z_Re_Fit (Ohm.cm2)", "Z_Im_Fit (Ohm.cm2)", "Err_Re_Fit (%)", "Err_Im_Fit (%)"
                    ]
                    writer.writerow(headers)
                    
                    for i in range(len(self.eis_data.freq)):
                        row = [
                            self.eis_data.freq[i], self.eis_data.Z_prime_0[i], self.eis_data.Z_double_prime_0[i],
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
                    writer.writerow(["Tau_DRT (s)", "Freq_DRT (Hz)", "Gamma (Ohm.cm2)"])
                    for i in range(len(self.eis_data.out_tau_vec)):
                        writer.writerow([
                            self.eis_data.out_tau_vec[i], 1 / (2 * np.pi * self.eis_data.out_tau_vec[i]), self.eis_data.gamma[i]
                        ])
                        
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