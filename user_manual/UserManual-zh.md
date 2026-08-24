# AutoEIS2ECM 使用说明（中文版）

## 声明

本软件及说明文档的版权归作者所有。本说明对应 `v1_1` 版本界面与功能。

## 1. 软件简介

**AutoEIS2ECM** 是一款面向电化学阻抗谱（EIS）的 DRT 辅助等效电路模型（ECM）自动辨识工具。软件的核心目标不是单纯最小化 EIS 曲线误差，而是把 EIS 拟合、DRT 谱峰识别、ZARC 元件物理先验和拟合后 DRT 谱形一致性检查结合起来，从而提高复杂电化学系统参数辨识的稳定性和可解释性。

当前版本支持：

- 导入 `.csv` / `.txt` 阻抗谱数据。
- 运行 Kramers-Kronig（KK / Lin-KK）一致性检查。
- 手动剔除或恢复异常 EIS 数据点。
- 基于 Tikhonov 正则化计算 E-DRT。
- 使用 GCV、mGCV、rGCV、LC 或自定义 `lambda` 选择正则化参数。
- 自动识别容性峰和低频感性峰，提取峰面积、时间常数和 ZARC 形状因子。
- 进行 `lambda` 灵敏度扫描，评估主峰稳定性。
- 自动组装包含 `R_ohm`、可选高频电感 `L_hf`、容性 ZARC 和感性 ZARC-like 支路的 ECM。
- 使用 CNLS 或 Differential Evolution（DE）进行 ECM 拟合。
- 支持 DRT 峰约束模式：EIS-only、DRT `n/tau` 约束、DRT `n/tau` + 弱 `R` 面积保持。
- 显示拟合后 ECM-DRT 分解，用于比较每个 ZARC 元件与 EIS-DRT 谱峰的对应关系。
- 导出完整 CSV 结果，包括参数、约束设置、KK 指标、误差指标、剔除点、EIS 残差、DRT 曲线和 ECM-DRT 分解。

典型应用对象包括燃料电池、锂离子电池、电解槽、超级电容和其他具有多时间尺度阻抗特征的电化学系统。

## 2. 软件安装与启动

本版本提供 Windows 免安装运行方式。解压发布包后，在解压目录中运行 `AutoEIS2ECM.exe` 即可启动。

<p align="center">
  <img src="fig_1.png" alt="图1 软件文件夹" />
</p>
<p align="center">图1 软件文件夹</p>

注意：`AutoEIS2ECM.exe` 必须与 `_internal` 文件夹位于同一目录下，否则程序无法正常启动。

## 3. 数据格式

导入数据应为无表头的三列文本或 CSV 文件：

```text
frequency_Hz, Z_real, Z_imag
```

要求：

- 第一列为频率，单位 Hz。
- 第二列为阻抗实部。
- 第三列为阻抗虚部。
- 数据点数量至少应满足 KK 和 DRT 计算需要，建议不少于 6 个有效频率点。
- 程序会按导入数据绘制 Nyquist 图，并在后续计算中记录被剔除的数据点。

## 4. 界面布局

<p align="center">
  <img src="fig_2.png" alt="图2 软件主界面" width="80%" />
</p>
<p align="center">图2 软件主界面</p>

主界面包含三个区域：

- **Configuration**：数据导入、参数设置、KK 检验、DRT 计算、ECM 拟合和结果导出。
- **Visualization**：Nyquist 图、KK 残差、E-DRT 谱、峰识别结果和 ECM-DRT 分解。
- **Dashboard**：文本结果、误差指标、参数诊断和自动绘制的等效电路图。

## 5. 推荐工作流程

### 5.1 导入 EIS 数据

点击 `1. Import EIS Data (.csv/.txt)` 选择数据文件。导入成功后，软件会显示文件名和频率范围，并绘制原始 Nyquist 图。

如果需要重新开始，点击 `Clear All` 清空当前数据、图像和拟合结果。

### 5.2 设置 DRT 与 ECM 参数

主要选项如下。

- `Inductance`
  选择是否在模型中包含高频电感。若高频端存在明显感性钩或测试线缆/夹具引入的电感效应，建议选择 `Include High-Freq L`。若不包含高频电感，程序会在 ECM 拟合中排除部分高频感性数据。

- `Reg Method` 与 `Custom lambda`
  选择 DRT 正则化参数的确定方式。`GCV`、`mGCV`、`rGCV` 和 `LC` 为自动策略；`Custom` 使用用户输入的 `lambda`，适合复现实验或压力测试。

- `Fit Method`
  `CNLS (Fast, for Pure Capacitive)` 适合常规容性谱，速度较快。
  `DE (Global, for Inductive Data)` 使用差分进化全局搜索，适合含低频感性弧或容易陷入局部最优的数据。

- `DRT Constraint`
  这是当前版本中连接 DRT 反演和 ECM 拟合的核心工具栏。其作用不是替代 EIS 拟合，而是在 ECM 参数优化时保留 DRT 给出的峰位、峰宽、面积和 ZARC 形状信息，避免最终模型只追求 Nyquist 曲线误差而偏离 DRT 谱结构。

  可选模式包括：

  - `DRT n/tau + weak R area`
    默认推荐模式。拟合目标同时包含 EIS 残差、DRT 估计的 `n` 与 `tau` 约束，以及较弱的峰面积 / 电阻贡献保持项。该模式适合大多数 PEMFC 或多时间常数体系，因为它能在 Nyquist 拟合和 DRT 峰结构一致性之间取得折中。

  - `DRT n/tau constrained`
    仅使用 DRT 提取的 ZARC 指数 `n` 和时间常数 `tau` 约束，不启用 `R` 面积保持。该模式适合希望重点约束峰位和峰宽，但允许各支路电阻根据 EIS 拟合自由调整的情况。

  - `EIS Only (Legacy)`
    传统 EIS-only 拟合模式。该模式不使用 DRT 峰约束，只最小化 EIS 复阻抗残差。它主要用于对照实验：如果 EIS-only 拟合误差较低但 ECM-DRT 分解明显偏离 EIS-DRT，说明单纯阻抗拟合可能存在参数退化或物理解释不足。

- `Use DRT n bounds/prior`
  该复选项显示当前模式是否启用 ZARC 指数 `n` 的 DRT 约束。在当前版本中，它由 `DRT Constraint` 模式自动控制，因此界面中通常为灰色不可手动切换。

  当该项启用时，每个 ZARC 元件的 `n` 会以 DRT 峰形估计值为中心设置硬边界，并额外加入软先验惩罚。其目的在于防止 ECM 拟合将 `n` 推向边界值，或通过异常改变 `n` 来补偿电阻、时间常数和峰面积的不匹配。

- `n window`
  `n window` 是 ZARC 指数 `n` 的硬边界半宽。默认值为 `0.08`，表示若 DRT 估计某峰的 `n_DRT = 0.90`，则 ECM 拟合中该元件的 `n` 通常被限制在约 `0.82-0.98` 范围内，同时仍受全局物理边界限制。

  较小的 `n window` 会强制 ECM 更接近 DRT 峰宽，适合 DRT 峰清晰、噪声较低的数据；较大的 `n window` 会给 EIS 拟合更多自由度，适合峰重叠明显、DRT 反演不稳定或边界峰不完整的数据。若导出结果中频繁出现 `near lower bound` 或 `near upper bound`，通常应检查峰识别是否合理，并考虑适当增大该窗口。

- `n weight`
  `n weight` 是 `n` 软先验惩罚权重，默认值为 `0.05`。硬边界决定参数允许范围，软先验决定参数在允许范围内是否倾向于靠近 `n_DRT`。权重越大，拟合越倾向于保留 DRT 给出的峰宽信息；权重越小，EIS 残差在优化中占比越高。

  如果 ECM-DRT 分量比 EIS-DRT 峰明显过窄或过宽，可适当提高 `n weight`。如果 EIS 拟合误差明显恶化，或某些峰的 DRT 估计本身不可靠，可降低该权重。

- `Use DRT tau bounds/prior`
  该复选项显示当前模式是否启用时间常数 `tau` 的 DRT 约束。与 `n` 约束类似，它由 `DRT Constraint` 模式自动控制。

  当该项启用时，每个 ZARC 元件的 `tau` 会围绕 DRT 峰位置设置 log10 坐标下的硬边界，并加入软先验。其作用是防止 ECM 拟合把某个元件移动到另一个峰的位置，尤其在多峰重叠、低频感性弧或高频小峰较弱时，该约束有助于保持元件与 DRT 峰的一一对应关系。

- `tau win`
  `tau win` 是时间常数约束窗口，单位为 log10 decade。默认值为 `0.50`，表示允许拟合时间常数相对 DRT 峰位上下浮动约 `10^0.5 = 3.16` 倍。例如 `tau_DRT = 1 s` 时，默认硬边界约为 `0.316-3.16 s`。

  较小的 `tau win` 会强制 ECM 元件贴近 DRT 峰位，适合峰位清晰的数据；较大的 `tau win` 允许元件在更宽频率范围内调整，适合低频端数据不完整、峰位受噪声影响或 DRT 峰存在拖尾的情况。当前代码会将该值限制在合理范围内，过小或过大的输入会被修正。

- `tau wt`
  `tau wt` 是时间常数软先验权重，默认值为 `0.01`。它惩罚 `log10(tau_ECM / tau_DRT)` 的偏离，使 ECM 元件在硬边界内仍倾向于靠近 DRT 峰位。

  若 ECM-DRT 分解显示某个 ZARC 分量整体偏移到相邻峰，或低频感性弧的动态响应时间明显偏离 DRT 末端峰位，可适当提高 `tau wt` 或减小 `tau win`。若 EIS 拟合无法收敛或残差显著变大，可降低该权重或增大窗口。

- `R wt`
  `R wt` 是 DRT 峰面积 / 电阻贡献的弱保持权重，默认值为 `0.02`。它仅在 `DRT n/tau + weak R area` 模式下启用。该项不把 `R` 固定为 DRT 面积值，而是在目标函数中加入弱惩罚，使每个 ZARC 支路的电阻贡献不要严重偏离对应 DRT 峰面积。

  该约束用于处理一种常见退化：ECM 通过改变多个支路的 `R`、`n` 和 `tau` 组合获得较好的 EIS 拟合，但单个 ECM-DRT 分量与 EIS-DRT 峰面积差异很大。适当的 `R wt` 可以提高 DRT 解释一致性。若 `R wt` 过大，可能牺牲 Nyquist 拟合；若过小，则 ECM-DRT 分解可能重新偏离 DRT 峰面积。

  对 PEMFC 数据，建议先使用默认模式和默认权重，观察 `ECM-DRT Decomposition`、`Rfit/Rdrt`、`tau_fit/tau_DRT` 和 `n_fit-n_DRT`。若总拟合良好但某个峰的 ECM-DRT 面积明显过大或过小，再逐步调整 `R wt`，不建议一次性设置过大的权重。

- `Fit Points`
  选择 ECM 拟合使用的频率点数量。`Use All Data` 使用全部有效点；`Max 50 Points (Fast)` 为默认加速模式；`Max 30 Points (Ultra Fast)` 用于快速预览。

- `Peak Sensit`
  控制 DRT 峰检测灵敏度。数值越小，越容易识别小峰，但也更可能引入噪声峰。程序同时使用最小峰距、边界峰规则和候选峰数量限制过滤伪峰。

- `Max Ind. Peaks`
  设置允许识别的低频感性峰数量，范围为 0 到 2。若不希望分析低频负 DRT 峰，设为 0。燃料电池低频感性弧分析通常可设为 1 或 2。

- `DRT Sign Mode`
  `Conventional DRT` 在全部时间常数上要求 `gamma >= 0`；`Fourth-Quadrant Strong Constraint` 是推荐的第四象限模式，沿用 v1.2 的系数分区，并在边界及以后强制重构 `gamma <= 0`；`Free Signed E-DRT` 在全时间常数域允许正负系数，仅用于诊断和敏感性对照。

- `Fourth-quadrant boundary (Auto/s)`
  仅用于第四象限强约束模式。默认 `Auto`：程序按频率从高到低排序，只识别最低频端连续、且至少含 2 个点的 `Im(Z)>0` 区段；高频引线电感造成的正虚部区段会被忽略。低频 `Im(Z)=0` 交点在对数频率上插值，并按 `tau_cut=1/(2*pi*f_cross)` 换算。小于 `tau_cut` 的 RBF 中心系数保持非负，大于等于该值的中心系数保持非正；最终重构曲线在该值及以后严格非正。阈值以前不逐点强制 gamma 非负，以保留低频 Gaussian RBF 的连续尾部。也可输入正的 tau 秒数用于手动/旧版对照；固定 `1 Hz` 或 `1 s` 已不再是默认规则。若最低频端没有可确认的第四象限区段，自动模式会停止并提示改用 Conventional DRT 或手动边界。

### 5.3 运行 KK Validation

点击 `2. Run KK Validation` 执行数据一致性检查。程序优先使用 `pyimpspec` 的 Lin-KK 测试；若不可用，则尝试 `impedance.py` 的 `linKK`。

输出包括：

- KK 方法。
- PASS-like 或 REVIEW 状态。
- RC 元件数量。
- KK 拟合 RMSE。
- 实部和虚部平均残差。
- 最大残差幅值。
- 伪卡方、估计噪声和 `log(F_ext)`（当后端可用时）。

`REVIEW` 是数据质量提醒，不是自动拒绝数据。若存在明显异常点，可进入点剔除流程。

### 5.4 剔除或恢复异常点

KK 检验后，`Edit Excluded Points` 按钮可用。点击后进入点剔除模式，再在 Nyquist 图上点击需要排除的数据点。被剔除点不会参与后续 DRT 和 ECM 拟合，并会在图中标记为 `Excluded`。

注意：

- 程序至少保留 6 个有效数据点。
- 剔除点后，KK、DRT 和 ECM 结果会被清空，需要重新运行。
- 点击 `Restore Excluded Points` 可恢复所有原始数据点。
- 剔除低频连续偏差点时应谨慎，因为这些点可能代表真实的非稳态、传质或水管理过程，而不一定是坏点。

### 5.5 计算 E-DRT 并获取 ECM 先验

点击 `3. Compute E-DRT & Get Priors`。程序会：

1. 根据当前数据、`lambda` 策略和 DRT 符号模式执行反演。
2. 计算 DRT 重构阻抗。
3. 识别容性峰和可选低频感性峰。
4. 对每个峰积分得到等效极化电阻 `R`。
5. 根据峰值高度和面积估计 ZARC 形状因子 `n`。
6. 记录峰位置对应的时间常数 `tau` 和特征频率。
7. 自动生成 ECM 元件数量和初始参数。

结果文本会显示符号模式、实际约束规则、非负/非正/自由系数数量、低频重构曲线非正保护点数量、求解后最大低频正值违反量、`R_ohm`、可选 `L_hf`、各个 C/I 峰参数和 E-DRT 重构误差等。

### 5.6 运行 Lambda Sensitivity

完成 E-DRT 后，可点击 `3b. Lambda Sensitivity`。程序会以当前 `lambda` 为中心测试：

```text
0.01x, 0.1x, 1x, 10x, 100x
```

输出包括：

- 峰数量变化范围。
- 主导峰电阻稳定性 `S_Rp`。
- 主导峰时间常数稳定性 `S_tau`。
- 各倍率下的容性峰/感性峰数量、主峰电阻、主峰频率、RMSE 和 WRMSE。

经验判断：`S_Rp < 0.2` 且 `S_tau < 0.2` decade 通常说明主导 DRT 峰较稳定。

### 5.7 运行 Exact ECM Fitting

点击 `4. Run Exact ECM Fitting`。程序会根据 DRT 先验自动组装 ECM：

```text
Z = R_ohm + optional L_hf + sum(ZARC_Ci) + sum(ZARC_Ij)
```

拟合目标由 `DRT Constraint` 控制：

- 在 `EIS Only (Legacy)` 模式下，仅最小化 EIS 复阻抗残差。
- 在 `DRT n/tau constrained` 模式下，拟合同时受到 DRT 峰的 `n` 和 `tau` 约束。
- 在 `DRT n/tau + weak R area` 模式下，额外加入弱 `R` 面积保持，使拟合结果兼顾 EIS 曲线误差和 DRT 峰结构一致性。

拟合使用 `soft_l1` 损失函数提升对异常点的稳健性。结果文本包括：

- 自动组装的 ECM 方程。
- 当前拟合目标。
- `n/tau/R` 约束设置。
- EIS 极化电阻参考值。
- 每个 ZARC 元件的拟合参数。
- DRT 先验与拟合结果的偏差诊断。
- ECM 极化电阻与 EIS 极化电阻的比例。
- RMSE、MAE、WRMSE、NRMSE、卡方、AIC 和 BIC。

若报告出现 `near lower bound`、`near upper bound`、`cap R suppressed` 或 `ind R amplified` 等提示，说明相应元件可能存在边界贴靠、参数耦合或过度补偿，应结合 DRT 谱和原始数据重新检查。

### 5.8 查看 ECM-DRT 分解

ECM 拟合完成后，点击 `Show ECM-DRT Decomposition`。程序会基于拟合后的 ZARC 参数计算每个元件的解析 DRT 分布，并在 DRT 图中叠加：

- 原始 EIS-DRT 曲线。
- 每个 ECM ZARC 元件对应的 DRT 曲线。
- ECM DRT 总和。

该功能用于判断 ECM 拟合结果是否不仅拟合了 Nyquist 曲线，而且在 DRT 谱峰位置、宽度、面积和正负峰结构上与 EIS-DRT 保持一致。图例支持点击隐藏或显示单个 ECM-DRT 分量。

### 5.9 导出结果

点击 `5. Export Results (.csv)` 保存完整结果。默认保存路径为 `v1_1/results/EIS_Fit_Full_Results.csv`。

导出的 CSV 包含以下主要部分：

- **Section 1: ECM Parameters**
  `lambda`、正则化策略、拟合目标、DRT 约束设置、EIS 极化电阻参考、ECM 极化电阻、DRT 初值和拟合后参数。

- **Section 1.2: Peak Detection Criteria**
  峰检测阈值、噪声底、最小峰距、候选峰数量、边界峰规则和伪峰过滤规则。

- **Section 1.3: ZARC N/TAU Constraints**
  每个 ZARC 元件的 DRT 目标值、硬边界、拟合值和偏差。

- **Section 1.4: ZARC Fit Diagnostics**
  `Rfit/Rdrt`、`tau_fit/tau_DRT`、`n_fit-n_DRT`、边界位置和警告信息。

- **Section 1.5: Lambda Sensitivity**
  仅当用户运行过 `Lambda Sensitivity` 时导出。

- **Section 1.6: Error Metrics**
  KK、E-DRT 和 ECM 拟合误差指标。

- **Section 1.7: Excluded Raw EIS Points**
  原始数据点、是否参与计算以及被剔除点记录。

- **Section 2: EIS Curves & Residuals**
  实验 EIS、KK 拟合、E-DRT 重构、ECM 拟合以及各自残差。

- **Section 3: DRT Curves**
  EIS-DRT 曲线、ECM-DRT 总和以及每个 ECM 元件对应的 DRT 分量。

<p align="center">
  <img src="fig_6.png" alt="图6-1 物理参数区导出数据" width="80%"/>
</p>
<p align="center">图6-1 物理参数区导出数据</p>

<p align="center">
  <img src="fig_7.png" alt="图6-2 阻抗谱曲线区导出数据" width="80%"/>
</p>
<p align="center">图6-2 阻抗谱曲线区导出数据</p>

<p align="center">
  <img src="fig_8.png" alt="图6-3 DRT 分布区导出数据" width="80%"/>
</p>
<p align="center">图6-3 DRT 分布区导出数据</p>

## 6. 图形结果说明

### 6.1 Nyquist 图

Nyquist 图可能包含以下曲线：

- `Included`：参与计算的原始 EIS 数据点。
- `Excluded`：用户手动剔除的数据点。
- `KK Fit`：KK / Lin-KK 一致性检查拟合曲线。
- `E-DRT Pre-fit`：DRT 重构得到的阻抗响应。
- `ECM Exact Fit`：最终 ECM 拟合曲线。

### 6.2 DRT 图

DRT 图可能包含以下内容：

- 黑色曲线：EIS-DRT 谱。
- 灰色水平线：`gamma = 0`，用于区分容性和感性区域。
- 上方彩色峰：容性峰 `C1, C2, ...`。
- 下方彩色峰：感性峰 `I1, I2, ...`。
- 虚线/点线分量：拟合后 ECM 元件对应的解析 DRT 分量。
- 红色总和曲线：ECM-DRT 总和。

### 6.3 ECM 电路图

ECM 图会根据识别出的峰自动绘制：

- 可选高频电感 `L_hf`。
- 欧姆电阻 `R_ohm`。
- 容性 ZARC 支路 `R_i || Q_i`。
- 低频感性 ZARC-like 支路，以红色显示。

感性支路用于表征低频负 DRT 峰或第四象限阻抗弧，是现象学支路。解释燃料电池低频响应时，应结合实验工况、水管理、气体传输和非稳态过程谨慎判断。

## 7. 结果解释建议

- 先查看 KK 结果。`REVIEW` 状态说明需要检查数据质量，但不代表必须丢弃数据。
- 若 `lambda` 灵敏度显示峰数或主峰位置剧烈变化，应谨慎解释小峰。
- 若 ECM 拟合误差很低但 ECM-DRT 分解与 EIS-DRT 峰形差异很大，应优先检查 DRT 约束模式、峰数量、`n/tau` 窗口和剔除点。
- 若 `ECM/EIS Rpol ratio` 偏离 1 较多，说明容性极化电阻总和与实验谱低频-高频截距差异较大。
- 对低频感性峰，不建议直接解释为真实电感元件，应称为低频感性或负阻抗现象学支路。

## 8. 软件与代码链接、文献引用

开源仓库：

```text
https://github.com/Yu97-CDU/AutoEIS2ECM
```

建议引用：

```text
Yu Jiang, Lei Huang, Chuanyu Sun, et al. Automated Decoupling of Complex Electrochemical Impedance Spectra via an Extended Distribution of Relaxation Times for Physics-Informed Equivalent Circuit Modeling. Electrochimica Acta. (Preparing)
```

## 9. 当前限制

- ECM 结构基于 ZARC 元件自动组装，复杂机理系统仍需人工结合实验背景解释。
- DRT 反演对频率范围、噪声水平和正则化参数敏感。
- 低频感性支路为现象学描述，不应脱离工况直接赋予单一物理机理。
- 手动剔除点会改变后续 DRT 和 ECM 结果，应在导出结果中保留剔除记录并在论文或报告中说明。
# AutoEIS2ECM v1.3：ECM 参数重复性测试

导入EIS文件后，右侧绘图区域顶部会持续显示当前数据文件名，例如`Data file: LR3RQ.csv`。该名称在KK、DRT和ECM重绘过程中保持不变，执行`Clear All`后恢复为`No data loaded`。

重复性测试按钮仅在 `Run Exact ECM Fitting` 成功后启用。点击 `5. Repeatability Test` 后，可在独立参数窗口中审核和修改 DRT 初始值，并为每个 `R`、`tau`、`n` 参数选择固定值、均匀分布、正态分布或对数均匀分布，同时设置扰动幅度与上下界。

每轮拟合均从独立抽样的初始参数开始，不继承上一轮的拟合结果。测试窗口显示执行进度并允许取消；单轮失败不会终止整批测试。完成后软件按弛豫时间统一支路顺序，报告均值、中位数、标准差、变异系数、5%–95%区间、相对主 ECM 拟合结果的偏差以及稳定性等级，并提供直方图和箱线图。

结果窗口通过 `Export ZIP Package` 将结果统一导出为一个 ZIP 压缩包。包内的 `repeatability_raw_runs.csv` 保存逐次拟合数据；`repeatability_report.csv` 合并测试元数据、初始值配置、参数统计和失败记录。若启用 matched EIS Only comparison，仅额外生成 `repeatability_eis_only_raw_runs.csv`。压缩包还包括 300 dpi 图像和 `README.txt`，后者记录数据文件名、测试模式、随机种子和成功/失败次数。若随后重新导入数据、调整有效数据点、重新计算 DRT 或重新运行 ECM fitting，旧的重复性测试状态将失效。

## ECM-DRT峰形一致性指标

ECM拟合完成后，软件在相同的对数弛豫时间网格上比较E-DRT曲线与由拟合ZARC参数解析重构的ECM-DRT曲线。`Normalized full-curve error`表示整条有符号DRT曲线的归一化L2误差；`Capacitive/Inductive shape error`分别评价正峰与负峰；峰面积相对误差评价阻抗贡献的一致性；`dominant tau shift`以十进制数量级表示主峰位置偏移。上述指标越接近零，表示ECM参数越能保留计算所得DRT的峰面积、峰位和峰宽，但它们不等同于物理机理确定性。

重复性结果中的`Mean ± SD`表示多组扰动初值下拟合参数的均值±标准差。例如`R1 = 0.325 ± 0.018 Ohm.cm2`中的`0.018`是算法识别离散程度，不是均值标准误，也不是实验测量不确定度。非对称分布还应结合`Median [P5, P95]`和CV共同解释。

### 两种重复性测试模式

`Initialization Robustness`为默认模式。软件固定原始DRT峰提取的先验中心、软先验和约束边界，只对优化器初值`p0`进行扰动，用于判断相同DRT约束下优化是否收敛到一致参数。`DRT Prior Robustness`则同时扰动DRT先验中心和优化初值，用于评价DRT峰面积、峰位或峰宽估计发生变化时的敏感性。两种结果不能混合作为同一种不确定度解释。

标准默认扰动修改为：ZARC电阻±10%，弛豫时间±0.10 decade，指数`n`±0.02；`R_ohm`和`L`默认固定。勾选matched EIS Only comparison后，软件使用完全相同的抽样初值和优化器随机种子分别运行当前DRT约束模式与EIS Only模式，以保证稳定性比较公平。20%、0.30 decade和0.05应作为单独的强压力测试设置，而不是默认DRT不确定度。
