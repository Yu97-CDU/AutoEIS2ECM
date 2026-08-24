# AutoEIS2ECM 当前算法原理说明

本文档对应当前版本的 `extend_GUI_hybrid.py` 主流程，用于说明 GUI 中 EIS 导入、KK validation、坏点剔除、DRT 反演、峰检测、ZARC-DRT 分峰、ECM 拟合、ECM-DRT 分解、PEMFC 极化电阻约束和结果评价指标背后的基本原理。

文档重点不是介绍一个理想化 DRT 软件，而是记录当前代码实际采用的数学假设、工程近似和可继续改进的位置。后续修改代码时，建议优先检查本文档中标注为“当前实现”和“局限”的部分。

## 当前回退状态

当前 `extend_GUI_hybrid.py` 已回退到 EIS-only ECM fitting 路径：DRT 只用于生成 `R/tau/n` 初值和绘图诊断，ECM 拟合目标只最小化 EIS 残差，不再使用 DRT curve penalty、DRT prior penalty、Rpol soft penalty 或 ZARC-DRT peak deconvolution 来改写 ECM 初值。

因此，本文中关于 `ZARC-DRT peak deconvolution`、`DRT-constrained ECM fitting`、`Strong Rpol Constraint` 和联合目标函数的内容应视为已暂停/归档的方法说明，而不是当前 GUI 主流程正在执行的拟合目标。当前 GUI 中的 `Rpol_EIS` 仍会作为参考指标输出，用于检查 `Rpol_ECM` 是否偏离实测 Nyquist 截距跨度。

## 1. 整体工作流

当前 GUI 的主要流程为：

1. 导入 EIS 数据：频率 `f`、实部 `Z'`、虚部 `Z''`。
2. 可选执行 KK validation，检查 EIS 数据是否大致满足线性、稳定、因果条件。
3. 可在 KK 后手动点击异常数据点，将其从后续 DRT 和 ECM 计算中剔除。
4. 运行 E-DRT / DRT 反演，得到 `gamma(tau)`、`R_ohm`、`L`。
5. 在 DRT 曲线上检测正峰和负峰。
6. 用峰面积法得到第一组 `R/tau/n` 初值。
7. 用解析 ZARC-DRT 分布对整条 DRT 曲线做 peak deconvolution，得到更一致的 `R/tau/n` 先验。
8. 构造以 `R || CPE`，也就是 ZARC 元件为主的 ECM。
9. 使用 CNLS 或 DE 拟合 EIS。
10. 拟合时可加入 DRT 曲线一致性约束、参数先验约束和 PEMFC 极化电阻约束。
11. 将 fitted ECM 中每个 ZARC 元件转换为 DRT 分量，并与 EIS-DRT 曲线叠加比较。
12. 导出 CSV，包括 EIS、KK、DRT、ECM 参数、误差指标、DRT 分解和被剔除点。

可以将当前方法理解为：

```text
EIS 数据
  -> KK 检查与坏点剔除
  -> Tikhonov DRT 反演
  -> DRT 峰检测
  -> ZARC-DRT 分峰反卷积
  -> DRT 约束的 ECM 拟合
  -> ECM-DRT 分解验证
```

## 2. EIS 和 DRT 的基本关系

EIS 测得的复阻抗为：

```math
Z(\omega)=Z'(\omega)+jZ''(\omega)
```

其中：

```math
\omega = 2\pi f
```

DRT 方法假设电化学系统的极化过程可以表示为许多不同时间常数 `tau` 的弛豫过程叠加。包含欧姆内阻和高频电感时，基本形式为：

```math
Z(\omega)
= R_{ohm} + j\omega L
+ \int_{-\infty}^{+\infty}
\frac{\gamma(\tau)}
{1+j\omega\tau}
d\ln\tau
```

其中：

- `R_ohm`：欧姆内阻，通常对应高频实轴截距附近的贡献。
- `L`：高频电感项，通常来自线缆、电极结构或测试夹具。
- `gamma(tau)`：弛豫时间分布函数。
- `tau`：时间常数。
- `d ln(tau)`：说明 DRT 的面积是在对数时间尺度上积分。

因此，某个 DRT 峰下的面积可以近似解释为对应过程的极化电阻：

```math
R_{p,k} = \int_{\ln\tau_{1,k}}^{\ln\tau_{2,k}} \gamma(\tau)d\ln\tau
```

当前代码中使用 Simpson 积分对峰面积进行数值计算。

## 3. Tikhonov 正则化 DRT 反演

DRT 反演是典型的不适定问题。直接从有限、带噪声的 EIS 数据反演 `gamma(tau)`，容易得到剧烈振荡且缺少物理意义的结果。

当前 `pyDRTtools.runs.simple_run()` 使用 Tikhonov 正则化思想，将连续积分方程离散化为矩阵问题：

```math
\mathbf{Z}_{exp} \approx \mathbf{A}\mathbf{x}
```

其中 `x` 包含离散化的 `gamma`，也可能包含 `R_ohm`、`L` 等项。正则化目标可写为：

```math
\min_{\mathbf{x}}
\left(
\|\mathbf{A}\mathbf{x}-\mathbf{Z}_{exp}\|_2^2
+ \lambda \|\mathbf{M}\mathbf{x}\|_2^2
\right)
```

其中：

- 第一项控制 EIS 拟合误差。
- 第二项控制 DRT 曲线的平滑性。
- `M` 是一阶或二阶导数型惩罚矩阵。
- `lambda` 是正则化系数。

`lambda` 越小，DRT 越容易贴合数据噪声，峰可能变尖、变多；`lambda` 越大，DRT 越平滑，峰可能合并或变宽。

### 3.1 v1.3 的离散化与符号约束

当前 GUI 使用核函数 `1/(1+j*omega*tau)`、`tau_i=1/f_i` 配置点、Gaussian RBF 展开、FWHM coefficient `0.5` 和一阶 Tikhonov 平滑；最终绘图时间网格为覆盖测量区间外各约半个 decade 的 200 个对数点。`lambda` 按 GUI 选择的 GCV/mGCV/rGCV/LC 或 Custom 规则确定。这里的 RBF 系数 `x_i` 与最终绘出的 `gamma(tau)=B*x` 不完全相同。

v1.3 提供三种互斥模式：

- `Conventional DRT`：所有 DRT RBF 系数满足 `x_i >= 0`。当前使用的 RBF 均为非负核，因此重构 `gamma(tau) >= 0`。
- `Fourth-Quadrant Strong Constraint`：推荐模式。`tau_i < tau_cut` 的 RBF 中心系数满足 `x_i >= 0`，`tau_i >= tau_cut` 的中心系数满足 `x_i <= 0`；同时在 `tau >= tau_cut` 的绘图网格上严格施加 `B*x <= 0`。阈值以前不额外施加 `B*x >= 0`，因为一个合法低频 Gaussian RBF 的连续尾部可能自然延伸至阈值以前；中高频独立负模态仍被中心系数分区禁止。
- `Free Signed E-DRT`：所有 DRT 系数自由取正负，仅保留串联 `R/L >= 0`，用于诊断和压力测试，不作为默认机理识别结果。

第四象限模式中的低频 `gamma <= 0` 仍是明确的强约束。默认边界为 `Auto`：只检测最低频端连续的 `Im(Z)>0` 区段，从而排除高频引线电感的正虚部区段；在对数频率上插值低频 `Im(Z)=0` 交点 `f_cross`，再依据 DRT 核的 `omega*tau=1` 关系取 `tau_cut=1/(2*pi*f_cross)`。这不是把每个阻抗点逐点映射为 gamma 符号；DRT 核仍具有积分耦合，因此还应检查频率覆盖、KK/残差及边界与 `lambda` 敏感性。

## 4. lambda 选取与敏感性分析

当前 GUI 支持以下 lambda 选取方式：

- `GCV`：广义交叉验证，用于平衡残差和模型复杂度。
- `mGCV`：更保守的 GCV 变体。
- `rGCV`：鲁棒 GCV 变体。
- `LC`：L-curve 思路，在残差和正则化范数之间寻找折中点。
- `Custom`：用户手动输入 lambda。

当前代码还提供 lambda sensitivity 分析。其思想是在当前 lambda 基础上测试：

```text
0.01x, 0.1x, 1x, 10x, 100x
```

对每个 lambda 重新运行 DRT、峰检测和 ZARC-DRT deconvolution，并记录：

- 峰数量变化。
- 主峰电阻 `R_dom` 的变化。
- 主峰时间常数 `tau_dom` 的变化。
- E-DRT 重构误差。

当前稳定性指标为：

```math
S_R = \frac{std(R_{dom})}{|mean(R_{dom})|}
```

```math
S_{\tau} = std(\log_{10}\tau_{dom})
```

经验判断：

- `S_R < 0.2` 且 `S_tau < 0.2 decade`：主峰较稳定。
- 峰数量随 lambda 大幅变化：峰检测和模型阶数不稳定。
- 主峰位置随 lambda 大幅漂移：该峰可能受正则化或噪声显著影响。

## 5. KK validation 原理

Kramers-Kronig validation 用于检查 EIS 数据是否大致满足：

- 线性。
- 稳定。
- 因果。
- 有限响应。

当前代码优先使用 `pyimpspec` 的 KK 测试；如果不可用，则使用 `impedance.py` 的 `linKK` 作为 fallback。

Lin-KK 的基本思想是用一组线性 RC 元件去拟合 EIS：

```math
Z_{KK}(\omega)
= R + j\omega L
+ \sum_{k=1}^{M}
\frac{R_k}{1+j\omega\tau_k}
```

如果 EIS 数据自洽，线性 RC 网络通常可以较好地重构实部和虚部，并且残差应较小、无明显系统偏差。

当前 GUI 输出：

- KK 使用的方法。
- RC 元件数量。
- KK 拟合 RMSE。
- `Z'` 和 `Z''` 平均残差。
- 最大残差。
- pseudo chi-square。
- estimated noise。

注意：当前 KK 结果被用于数据质量判断，不直接自动删除数据点。用户可以根据 KK 残差图，在 GUI 中手动剔除异常点。

## 6. 手动剔除异常点

KK validation 后，GUI 允许进入 `Edit Excluded Points` 模式。在 Nyquist 图上点击某个数据点后：

1. 该点在图中用红色 `x` 标记。
2. 该点对应的布尔掩码 `data_include_mask` 设为 `False`。
3. 后续 DRT、lambda sensitivity、ECM fitting 都只使用未剔除点。
4. 旧的 KK、DRT、ECM 结果会被清空，防止旧结果和新数据长度不一致。

这一功能的思想是：KK validation 不直接替用户决定数据是否有效，而是提供残差信息；最终是否剔除由用户结合实验背景判断。

CSV 中会导出全部原始点及其 included/excluded 状态。

## 7. DRT 峰检测和峰面积参数

当前代码将 DRT 分为正峰和负峰：

```text
gamma_cap = max(gamma, 0)
gamma_ind = max(-gamma, 0)
```

其中：

- 正峰用于构造常规 capacitive ZARC 元件。
- 负峰用于构造 inductive 或负阻抗 ZARC 元件。

### 7.1 峰检测阈值

当前峰检测使用 `scipy.signal.find_peaks` 的 prominence 规则。实际 prominence 阈值为：

```math
prom = max(user\_prominence\_fraction \cdot max(\gamma_{sub}), noise\_floor)
```

其中：

```math
noise\_floor =
\begin{cases}
10^{-4} max(|\gamma|), & max(|\gamma|)>10^{-8} \\
10^{-6}, & otherwise
\end{cases}
```

同时设置最小峰距离：

```text
distance = 3 grid points
```

当前最多保留：

- 正峰：最多 7 个。
- 负峰：由 GUI 中 `Max Ind. Peaks` 控制，最多 2 个。

`scipy.signal.find_peaks` 本身不会把数组首尾点识别为峰。对于 PEMFC 的低频负阻抗环，DRT 曲线在最大 `tau` 端可能仍处于上升或拖尾状态，如果不处理端点，会漏掉末端面积。因此当前代码额外加入 boundary peak rule：

- 若高频端或低频端点高于 prominence/edge threshold；
- 且端点高于相邻点；
- 则该端点会被作为候选峰加入后续峰面积积分。

这项规则尤其用于保留低频大 `tau` 端的负阻抗尾部面积。

### 7.2 峰边界

多个峰被检测出后，代码在相邻峰之间寻找局部谷值作为峰边界。第 `k` 个峰的积分区间由前后谷值确定。

### 7.3 峰面积

峰面积通过：

```math
R_{p,k}=\int_{\ln\tau_1}^{\ln\tau_2}\gamma(\tau)d\ln\tau
```

计算。正峰得到：

```text
R_cap > 0
```

负峰先对 `-gamma` 积分，再赋予负号：

```text
R_ind = - area(-gamma)
```

### 7.4 DRT 峰的 n 估计算法

ZARC 元件中的 `n` 是 CPE 指数或分散指数。它决定单个 ZARC 峰在 DRT 空间中的宽窄：`n` 越接近 1，峰越尖锐，越接近理想 `R||C` 单时间常数过程；`n` 越小，峰越宽，说明弛豫过程越分散。

当前软件中，DRT 阶段的 `n` 主要用于生成 ECM 初值、构建 `n` 的约束中心，以及在 ECM-DRT 分解中判断拟合后 ZARC 分量是否与 EIS-DRT 峰形一致。需要区分：

- `n_DRT`：由 DRT 峰形估计得到，是先验或初值。
- `n_fit`：由 ECM 对 EIS 的 CNLS/DE 拟合得到，是最终模型参数。

因此，`n_DRT` 的计算方法会直接影响 ECM 初值和后续约束强度。当前和后续可选算法主要有三类。

#### 7.4.1 峰高/峰面积法

这是当前 `v1_1/pyDRTtools/peak_extraction.py` 中实际使用的快速估计算法。其输入为：

- 峰顶高度 `gamma_max`。
- 峰积分面积 `R_p`。
- 峰边界 `[tau_1, tau_2]`。

其中峰面积为：

```math
R_p
=
\int_{\ln\tau_1}^{\ln\tau_2}
\gamma(\tau)d\ln\tau
```

`n` 的估计式为：

```math
n \approx \frac{2}{\pi}
\arctan
\left(
2\pi \frac{\gamma_{max}}{R_p}
\right)
```

该公式来自 ZARC 解析 DRT 峰的峰高-面积关系。对于理想 ZARC：

```math
\gamma_{max}
=
\frac{R_p}{2\pi}
\tan\left(\frac{n\pi}{2}\right)
```

整理后即可得到上式。其含义是：

- `gamma_max/R_p` 越大，峰越尖，`n` 越接近 1。
- `gamma_max/R_p` 越小，峰越宽，`n` 越小。

优点：

- 计算速度快。
- 不需要额外非线性拟合。
- 适合作为 ECM 初值或 ZARC 峰形拟合的初始猜测。

局限：

- 对峰边界非常敏感。
- 对重叠峰、肩峰和边界峰敏感。
- 当低频负阻抗峰只显示一部分拖尾时，`R_p` 可能被低估或高估，从而使 `n` 偏大或偏小。
- 当正则化参数 `lambda` 改变峰高和峰宽时，`n` 会随之改变。

因此，该方法适合单峰、分离良好、峰面积完整的情况。对于 PEMFC 中的强重叠峰、低频感性弧或末端边界峰，应将其视为快速估计，而不是最终物理结论。

#### 7.4.2 ZARC 解析峰形拟合法

第二种算法是直接用 ZARC 的解析 DRT 峰形拟合局部 DRT 峰，也可称为 ZARC peak deconvolution。该方法不只利用峰顶和面积两个量，而是利用整个峰区间的形状。

ZARC 元件的解析 DRT 分布为：

```math
\gamma_{ZARC}(\tau;R,\tau_0,n)
=
\frac{
R\sin(n\pi)
}{
2\pi
\left[
\cosh
\left(
n\ln\frac{\tau}{\tau_0}
\right)
+
\cos(n\pi)
\right]
}
```

对单个峰区间，可求解：

```math
\min_{R,\tau_0,n}
\sum_{k\in\Omega_{peak}}
\left[
\gamma_{EIS-DRT}(\tau_k)
-
\gamma_{ZARC}(\tau_k;R,\tau_0,n)
\right]^2
```

其中：

- `R` 控制峰面积。
- `tau_0` 控制峰位置。
- `n` 控制峰宽和峰形。
- `Omega_peak` 是该峰对应的局部 `tau` 区间。

实际实现时，通常用峰高/峰面积法给初值：

```text
R_init    = peak area
tau_init  = tau at gamma_max
n_init    = height/area estimate
```

再设置边界：

```text
R > 0 for capacitive peaks
R < 0 for inductive/negative peaks after sign restoration
tau within local peak window
0.2 <= n <= 0.995
```

优点：

- 与 ECM 中的 `R||CPE / ZARC` 元件定义一致。
- 能利用完整峰形，而不是只用峰高和面积。
- 对判断 ECM-DRT 分量是否贴近 EIS-DRT 更直接。
- 适合作为 DRT-constrained ECM fitting 的先验来源。

局限：

- 需要非线性最小二乘，计算量更大。
- 对初值和峰数量敏感。
- 强重叠峰可能出现参数交换，即两个相邻峰的 `R/tau/n` 身份互换。
- 如果 EIS-DRT 本身受过强正则化影响，拟合得到的 `n` 仍会继承该偏差。

因此，该方法适合作为比峰高/面积法更物理的 `n_DRT` 估计方式。建议流程为：

```text
峰检测
-> 峰面积法给 R/tau/n 初值
-> 局部或全局 ZARC-DRT 峰形拟合
-> 得到 n_DRT_deconv
-> 作为 ECM fitting 的 n 约束中心
```

#### 7.4.3 FWHM 半峰宽反推法

第三种算法是用 DRT 峰的半峰宽反推 `n`。该方法利用 ZARC 解析 DRT 峰宽与 `n` 的理论关系。

令：

```math
u=\ln\frac{\tau}{\tau_0}
```

对于 ZARC DRT 峰，峰顶在 `u=0`。半峰高位置满足：

```math
\gamma(u_{1/2})
=
\frac{1}{2}\gamma_{max}
```

由解析式可得：

```math
\cosh(nu_{1/2})
=
2+\cos(n\pi)
```

因此半峰全宽在自然对数时间尺度上为：

```math
W_{\ln\tau}
=
2u_{1/2}
=
\frac{
2\operatorname{arcosh}
\left[
2+\cos(n\pi)
\right]
}{n}
```

若从 DRT 曲线上测得半峰宽：

```math
W_{\ln\tau,obs}
=
\ln(\tau_{right})-\ln(\tau_{left})
```

则可通过求解一维方程得到 `n`：

```math
W_{\ln\tau,obs}
=
\frac{
2\operatorname{arcosh}
\left[
2+\cos(n\pi)
\right]
}{n}
```

如果半峰宽以 log10 decade 表示：

```math
W_{\ln\tau,obs}
=
\ln(10)W_{\log_{10}\tau,obs}
```

优点：

- 物理意义直观：峰越窄，`n` 越接近 1；峰越宽，`n` 越小。
- 不依赖峰面积绝对值，因此对面积积分边界的敏感性低于峰高/面积法。
- 可作为峰高/面积法和 ZARC 拟合法之间的中间验证指标。

局限：

- 需要峰两侧都能达到半峰高，因此对边界峰不适用。
- 对噪声、肩峰和重叠峰敏感。
- 对明显非对称峰不稳健，因为理想 ZARC 峰在 `ln(tau)` 坐标下近似对称。
- 对低频末端拖尾峰，常常无法获得完整右侧半峰宽。

因此，FWHM 法更适合独立、对称、完整的 DRT 峰。对于 PEMFC 低频感性弧或频率边界附近的峰，应谨慎使用。

#### 7.4.4 三种方法的建议定位

三种 `n_DRT` 估计方法的作用不同：

| 方法 | 当前定位 | 优点 | 主要风险 |
|---|---|---|---|
| 峰高/峰面积法 | 当前代码实际使用的快速初值 | 快、简单、可直接从峰面积得到 | 对峰边界、重叠峰和边界峰敏感 |
| ZARC 解析峰形拟合法 | 建议作为主改进算法或 deconvolution 先验 | 与 ECM 元件一致，利用完整峰形 | 非线性拟合依赖初值和峰数量 |
| FWHM 半峰宽法 | 建议作为辅助诊断或一致性检查 | 直观，不直接依赖面积积分 | 不适合边界峰、非对称峰和强重叠峰 |

推荐的后续算法结构为：

```text
1. 峰高/峰面积法：生成 R/tau/n 初值
2. FWHM 法：检查 n 是否与峰宽量级一致
3. ZARC 峰形拟合法：给出最终 n_DRT prior
4. ECM fitting：在 EIS 残差和 DRT prior 之间优化得到 n_fit
```

最终报告中应同时区分 `n_area`、`n_FWHM`、`n_ZARC-DRT` 和 `n_fit`。如果四者差异较大，说明该峰的形状解释不稳定，应结合 `lambda sensitivity`、峰边界、ECM-DRT decomposition 和原始 Nyquist 曲线共同判断。

## 8. R||CPE / ZARC 元件

当前 ECM 的核心单元是 ZARC，也就是 `R || CPE` 的等效写法：

```math
Z_{ZARC}(\omega)
= \frac{R}{1+(j\omega\tau)^n}
```

其中：

- `R` 是该过程的极化电阻。
- `tau` 是特征时间常数。
- `n` 是 CPE 指数或分散指数。

当 `n=1` 时：

```math
Z_{ZARC} = \frac{R}{1+j\omega\tau}
```

退化为理想 `R || C` 弛豫过程。

当 `0<n<1` 时，Nyquist 半圆被压扁，对应更宽的弛豫时间分布。

当前完整 ECM 形式为：

```math
Z_{model}(\omega)
= R_{ohm}
+ j\omega L
+ \sum_i
\frac{R_{cap,i}}{1+(j\omega\tau_{cap,i})^{n_{cap,i}}}
+ \sum_k
\frac{R_{ind,k}}{1+(j\omega\tau_{ind,k})^{n_{ind,k}}}
```

其中 `R_ind < 0` 时，对应负阻抗或感抗相关分支。

## 9. ZARC 的解析 DRT 分布

为了比较 ECM 元件和 EIS-DRT 曲线，当前代码使用 ZARC 元件的解析 DRT 分布。

对于：

```math
Z_{ZARC}(\omega)=\frac{R}{1+(j\omega\tau_0)^n}
```

其对应的 DRT 分布可写为：

```math
\gamma_{ZARC}(\tau)
=
\frac{
R\sin(n\pi)
}{
2\pi
\left[
\cosh
\left(
n\ln\frac{\tau}{\tau_0}
\right)
+\cos(n\pi)
\right]
}
```

当前实现中：

- `n` 被限制在 `[0.05, 0.995]` 用于绘图和数值稳定。
- 在有限 `tau` 网格上，对每个 ZARC-DRT 分量重新缩放，使其在当前 `ln(tau)` 网格上的面积等于该元件的 `R`。

缩放原因是理论解析式的面积等于 `R` 是在无限对数时间范围内成立；GUI 中只显示有限 `tau` 网格，不缩放会导致面积比较不直观。

对负阻抗分支，如果 `R_ind < 0`，解析 DRT 分量自然为负峰。

## 10. ZARC-DRT peak deconvolution

峰面积法得到的 `R/tau/n` 有时与最终 ECM 拟合差异较大，尤其当峰重叠或 `n` 被 EIS 拟合自由漂移时。

为解决这一问题，当前代码新增了全范围 ZARC-DRT peak deconvolution。其目标不是直接拟合 EIS，而是在 DRT 空间中寻找一组 ZARC 分量，使：

```math
\gamma_{EIS-DRT}(\tau)
\approx
\sum_k \gamma_{ZARC,k}(\tau)
```

优化变量为每个峰的：

```text
log(|R_k|), log(tau_k), n_k
```

使用对数变量是为了保证：

- `|R| > 0`
- `tau > 0`
- 参数变化更适合数量级优化

### 10.1 目标函数

当前 deconvolution 主要残差为：

```math
r_{\gamma}
=
\frac{
\gamma_{model}(\tau)-\gamma_{target}(\tau)
}{
scale_{\gamma}
}
```

其中：

```math
scale_{\gamma}=P95(|\gamma|)
```

此外加入弱锚定项，避免相邻峰交换身份：

```math
r_{\tau,k}=0.08
\left(
\ln\tau_k-\ln\tau_{k,area}
\right)
```

```math
r_{n,k}=0.04
\frac{n_k-n_{k,area}}{0.10}
```

这里的 `area` 表示峰面积法得到的初始参数。

### 10.2 参数边界

当前 deconvolution 的经验边界为：

```text
|R|: 0.02x 到 50x 初始峰面积
tau: tau0/30 到 tau0*30
n: 0.20 到 0.995
```

这些边界给了 deconvolution 足够自由度，同时避免某个峰漂移到完全无关的区域。

### 10.3 输出意义

CSV 中保存三层参数：

1. `area`：峰面积法初值。
2. `deconv`：DRT 空间 ZARC 分解得到的先验。
3. `fit`：最终 ECM 拟合结果。

如果 `area -> deconv` 已经变化很大，说明 DRT 峰面积法本身不足；如果 `deconv -> fit` 变化很大，说明 EIS 拟合阶段使参数偏离了 DRT 形状。

## 11. CNLS / DE ECM 拟合

当前 ECM 拟合支持两种优化方式：

- CNLS：使用 `scipy.optimize.least_squares`，速度较快。
- DE：使用 `scipy.optimize.differential_evolution`，全局搜索能力更强，但速度较慢。

基础 EIS 残差为：

```math
r_{Re}
=
\frac{Re(Z_{model})-Re(Z_{exp})}{\sqrt{|Z_{exp}|}}
```

```math
r_{Im}
=
\frac{Im(Z_{model})-Im(Z_{exp})}{\sqrt{|Z_{exp}|}}
```

完整残差向量为实部和虚部残差拼接：

```math
\mathbf{r}_{EIS}
=
[r_{Re}, r_{Im}]
```

使用 `sqrt(|Z_exp|)` 加权，是为了降低大阻抗区域对目标函数的绝对主导作用。

## 12. DRT-constrained ECM fitting

仅靠 EIS 残差可能导致 ECM 参数虽然能拟合 Nyquist 曲线，但各 ZARC 元件的 DRT 分量与 EIS-DRT 曲线严重不一致。

为解决这个问题，当前代码加入 DRT-constrained fitting。其思想对应联合目标函数：

```math
J
=
J_{EIS}
+ \alpha J_{DRT}
+ \beta J_{prior}
+ J_{Rpol}
```

在数值实现中，`least_squares` 接收的是残差向量，优化器最小化残差平方和。因此代码将 `J_EIS`、`J_DRT`、`J_prior`、`J_Rpol` 分别写成残差块，再按权重拼接。

### 12.1 DRT 曲线一致性残差

```math
\mathbf{r}_{DRT-curve}
=
\frac{
\gamma_{ECM-sum}(\tau)
-
\gamma_{EIS-DRT}(\tau)
}{
scale_{\gamma}
}
```

其中：

```math
\gamma_{ECM-sum}(\tau)
=
\sum_k \gamma_{ZARC,k}(\tau)
```

该项要求最终 ECM 的 ZARC 分量叠加后仍然接近 EIS-DRT 曲线。

### 12.2 参数先验残差

每个 ZARC 元件还会受到 deconvolution prior 的约束。当前实现采用与联合目标一致的形式：

```math
r_R
=
\frac{
R_{fit}-R_{DRT}
}{
|R_{DRT}|
}
```

```math
r_{\tau}
=
\ln(\tau_{fit}/\tau_{prior})
```

```math
r_n
=
n_{fit}-n_{prior}
```

因此：

- `R` 以相对误差约束。
- `tau` 以对数比值约束。
- `n` 以绝对差值约束。

当前代码将 `R/tau` prior 和 `n` prior 分开加权，因为 `n` 的退化问题更明显，尤其在低频负阻抗环中更需要单独增强。

在进入 ECM 拟合前，代码还会先检查 DRT deconvolution 得到的正向极化电阻总和：

```math
R_{pol,prior}
=
\sum_i max(0,R_{cap,i,DRT})
```

如果存在有效的实测 `Rpol_EIS`，则先将所有正向 `R_cap` 按同一个比例缩放：

```math
s
=
\frac{R_{pol,EIS}}{R_{pol,prior}}
```

```math
R_{cap,i,prior}^{scaled}
=
sR_{cap,i,DRT}
```

这样做的含义是：`Rpol_EIS` 决定总极化电阻，DRT 决定各峰的相对分配、`tau` 和 `n`。随后联合拟合在这个 `Rpol-scaled prior` 基础上优化，而不是让未缩放的 DRT 面积和实测 Rpol 互相冲突。

### 12.3 GUI 中的约束模式

当前 GUI 提供：

- `Balanced DRT Constraint`
- `Strong Rpol Constraint`
- `EIS Only (Legacy)`

不同模式会改变：

- DRT 曲线一致性权重。
- `R/tau` 参数先验权重。
- `n` 参数贴近 DRT deconvolution prior 的权重。
- `Rpol_ECM` 贴近实测 `Rpol_EIS` 的权重。
- `R/tau/n` 的拟合边界。

当前设计中，`Rpol_EIS` 是最直接的实测约束，因此所有模式都保留 `Rpol` 目标约束。当前默认选择 `Strong Rpol Constraint`，优先恢复整体 EIS/Rpol 拟合稳定性。三种模式的区别在于：

- `Balanced DRT Constraint`：以 `Rpol` 和 EIS 拟合为主，同时给 `J_DRT`、`R/tau prior` 和 `n prior` 较弱权重，用作 DRT 一致性辅助，而不是让 DRT 约束压过 Nyquist/Rpol。
- `Strong Rpol Constraint`：关闭 DRT 曲线和 DRT 参数先验，只保留 EIS 残差与更强的 `Rpol` 目标约束。该模式是当前默认模式，用于优先保证整体 Nyquist/EIS 拟合，同时防止 `sum(R_cap)` 偏离实测 `Rpol_EIS`。
- `EIS Only (Legacy)`：关闭 DRT 曲线和 DRT 参数先验，仅保留 EIS 残差与 `Rpol` 目标约束，主要用于对比。

GUI 拟合输出中会给出：

```text
J_EIS
J_DRT
J_Rtau_prior
J_n_prior
J_Rpol
```

这五个量用于判断当前问题是 EIS 拟合不足、ECM-DRT 偏离过大，还是 prior/Rpol 约束过强。

## 13. PEMFC 极化电阻 Rpol 约束

对 PEMFC 而言，Nyquist 图通常具有较明确的高频实轴截距和低频实轴截距。两者之间的实轴距离代表实测总极化电阻：

```math
R_{pol,EIS}
=
|R_{low}-R_{high}|
```

当前代码优先使用 `Z''=0` 截距插值法估计 `Rpol_EIS`。

### 13.1 截距插值方法

先按频率从高到低排序。若相邻两个数据点满足：

```math
Z''_i \cdot Z''_{i+1} < 0
```

说明 `Z''=0` 在这两个点之间。用线性插值得到截距：

```math
\alpha
=
\frac{-Z''_i}{Z''_{i+1}-Z''_i}
```

```math
R_{cross}
=
Z'_i+\alpha(Z'_{i+1}-Z'_i)
```

最高频过零截距作为 `R_high`，最低频过零截距作为 `R_low`。

如果首尾点本身接近 `Z''=0`，也会作为截距候选。

### 13.2 fallback

如果有效截距少于 2 个，说明该 EIS 数据没有完整显示两个实轴截距。此时退回较保守的分位数估计：

```math
R_{pol,EIS}
=
P95(Z')-P5(Z')
```

CSV 和 GUI 会明确标注：

```text
Rpol method = Z''=0 intercept interpolation
```

或：

```text
Rpol method = P95-P5 fallback
```

### 13.3 ECM 极化电阻

当前 ECM 中，常规正向极化过程由正的 capacitive ZARC 元件表示。因此：

```math
R_{pol,ECM}
=
\sum_i max(0,R_{cap,i})
```

负阻抗分支 `R_ind < 0` 不计入正向总极化电阻。

### 13.4 约束惩罚

当前代码将 `Rpol_EIS` 视为目标值，而不是上限值。原因是 PEMFC 的高频和低频实轴截距通常可以直接从 EIS 测得，`Rpol_EIS` 比 DRT 分解得到的单个 `Rpt/Rct/Rmt` 更直接。因此，如果 `Rpol_ECM` 偏大或偏小，都会受到惩罚。

软约束残差为：

```math
r_{Rpol}
=
w_{Rpol}
\frac{
R_{pol,ECM}-R_{pol,EIS}
}{
R_{pol,EIS}
}
```

其中 `w_Rpol` 是模式相关权重。当前 GUI 中不同模式的典型权重为：

- `EIS Only (Legacy)`：`w_Rpol = 25`
- `Balanced DRT Constraint`：`w_Rpol = 35`
- `Strong Rpol Constraint`：`w_Rpol = 80`

该惩罚会乘以 EIS 残差向量长度的平方根，使其在总目标函数中具有明显权重。这样做的效果是：先要求 ECM 的总极化电阻贴近实测 `Rpol_EIS`。在 `Balanced DRT Constraint` 中，还会进一步通过 DRT deconvolution prior 和 `n` 约束分配各个 ZARC 元件的 `R/tau/n`；在 `Strong Rpol Constraint` 中，则优先保证整体 EIS 拟合和 `Rpol` 一致性。

这一项的作用不只是防止 `Rpol_ECM` 过大，也防止 `Rpol_ECM` 过小。若 `Rpol_ECM` 明显小于 `Rpol_EIS`，说明 ECM 中的正向极化过程总量不足，即使局部 Nyquist 残差看起来可接受，也不符合实测极化电阻。若 `Rpol_ECM` 明显大于 `Rpol_EIS`，则说明模型通过过度放大多个 `R_cap` 获得了非物理分解。

## 14. ECM-DRT Decomposition

当前 GUI 中的 `Show ECM-DRT Decomposition` 用于检查 fitted ECM 是否与 EIS-DRT 形状一致。

每个 fitted ZARC 元件都会转换为解析 DRT 分布：

```math
\gamma_{ZARC,k}(\tau)
```

然后绘制：

- 黑线：EIS-DRT `gamma(tau)`。
- 彩色虚线或点线：每个 ECM ZARC 元件的 DRT 分量。
- 红线：所有 ECM-DRT 分量之和。

这一步非常重要，因为单纯 Nyquist 拟合好并不代表 ECM 参数分解合理。若红线与黑线差异很大，说明：

- 峰数量可能不合适。
- 某些 `R/tau/n` 发生了非物理漂移。
- DRT 反演或正则化选择可能导致峰形偏差。
- ZARC 模型可能不足以描述该过程。

## 15. 拟合评价指标

当前代码除 RMSE 和 APE 外，还导出多种指标。

### 15.1 RMSE

```math
RMSE
=
\sqrt{
\frac{1}{N}
\sum_i
|Z_{model,i}-Z_{exp,i}|^2
}
```

### 15.2 MAE

```math
MAE
=
\frac{1}{N}
\sum_i
|Z_{model,i}-Z_{exp,i}|
```

### 15.3 WRMSE

```math
WRMSE
=
\sqrt{
\frac{1}{N}
\sum_i
\left(
\frac{|Z_{model,i}-Z_{exp,i}|}{|Z_{exp,i}|}
\right)^2
}
```

WRMSE 更接近相对误差，对阻抗数量级变化较大的数据更稳健。

### 15.4 NRMSE

```math
NRMSE
=
\frac{RMSE}{max(|Z_{exp}|)-min(|Z_{exp}|)}
```

### 15.5 weighted chi-square

当前实现中：

```math
\chi^2
=
\sum_i
\left(
\frac{|Z_{model,i}-Z_{exp,i}|}{|Z_{exp,i}|}
\right)^2
```

严格统计意义上的 chi-square 需要已知每个点的测量标准差 `sigma_i`：

```math
\chi^2
=
\sum_i
\frac{|Z_{model,i}-Z_{exp,i}|^2}{\sigma_i^2}
```

当前代码没有真实测量噪声 `sigma_i`，所以这里的 chi-square 是相对阻抗加权残差平方和，不应过度解释为严格统计检验。

### 15.6 reduced chi-square

```math
\chi^2_{red}
=
\frac{\chi^2}{2N-p}
```

其中：

- `2N` 是实部和虚部的观测数。
- `p` 是拟合参数数量。

### 15.7 AIC 和 BIC

当前实现为：

```math
AIC
=
2p+n_{obs}\ln(RSS/n_{obs})
```

```math
BIC
=
p\ln(n_{obs})+n_{obs}\ln(RSS/n_{obs})
```

其中：

- `RSS` 是实部和虚部残差平方和。
- `p` 是参数数量。
- `n_obs=2N`。

AIC/BIC 用于比较同一数据集上的不同模型。绝对值为负并不异常，因为当 `RSS/n_obs < 1` 时，对数项为负。更重要的是相同数据下不同模型之间的相对大小：

- AIC/BIC 越小，模型在拟合精度和复杂度之间的折中越好。
- 不能用不同数据集之间的 AIC/BIC 绝对值直接比较。

## 16. 当前方法的主要局限和后续修改方向

### 16.1 DRT 正则化影响峰形

DRT 曲线受 lambda 显著影响。lambda 过小会产生伪峰，lambda 过大会合并峰。后续可考虑：

- 自动给出 lambda sensitivity 可信度等级。
- 在 GUI 中显示不同 lambda 下的 DRT 曲线叠加。
- 对不稳定峰降低 ECM 构建优先级。

### 16.2 峰检测仍是启发式

当前峰检测依赖 prominence、distance 和最大峰数量。对强重叠峰、边界峰和低频漂移峰仍可能不稳定。后续可考虑：

- 使用二阶导数或曲率辅助判断峰。
- 对边界峰单独标记为 low-confidence。
- 使用 bootstrap 或噪声扰动检查峰稳定性。

### 16.3 ZARC-DRT deconvolution 依赖初始峰数量

deconvolution 只优化已经检测到的峰。如果峰数量本身错了，deconvolution 无法自动修正模型阶数。后续可考虑：

- 对 `N_peak-1`、`N_peak`、`N_peak+1` 做模型选择。
- 结合 AIC/BIC、DRT WRMSE、ECM-DRT mismatch 共同判断。

### 16.4 EIS 拟合和 DRT 一致性之间存在权衡

强 DRT 约束会提高物理一致性，但可能牺牲 Nyquist 残差。弱约束会提高拟合自由度，但可能造成 ZARC 参数漂移。

后续可考虑把 DRT constraint strength 做成连续滑块，并实时显示：

```text
EIS RMSE vs ECM-DRT WRMSE
```

### 16.5 PEMFC Rpol 约束依赖截距质量

当 EIS 曲线没有清楚的两个 `Z''=0` 截距时，当前会 fallback 到分位数法。对于 PEMFC 数据，建议优先保证测量频段覆盖高频和低频两个截距。

后续可考虑：

- 在 GUI 中显示截距点位置。
- 允许用户手动选择高频和低频截距。
- 对低频感抗环或负阻抗环单独设置 Rpol 解释规则。

### 16.6 负阻抗分支的物理解释需谨慎

`R_ind < 0` 的 ZARC 分支可以拟合负阻抗或感抗相关形状，但其物理意义不一定等同于常规极化过程。后续应结合 PEMFC 机理判断：

- 气体传输。
- 水管理。
- 阳极/阴极耦合。
- 控制系统或测试系统引入的低频响应。

## 17. 建议的后续审查顺序

为了定位模型问题，建议按以下顺序检查：

1. KK residual 是否存在明显异常点。
2. 是否剔除了异常点。
3. DRT 曲线是否对 lambda 稳定。
4. 峰数量是否稳定。
5. ZARC-DRT deconvolution 的 WRMSE 是否较小。
6. ECM-DRT sum 是否贴近 EIS-DRT。
7. `Rpol_ECM` 是否超过 `Rpol_EIS`。
8. `n_fit` 是否显著偏离 `n_deconv`。
9. AIC/BIC 是否支持当前峰数量。
10. 如果 Nyquist 拟合好但 ECM-DRT 差，优先调整约束模式或峰数量，而不是只追求更低 RMSE。
