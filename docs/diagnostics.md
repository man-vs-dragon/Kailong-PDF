# 贝叶斯采样诊断

按 **F9** 完成精修，再按 **F4** 选择 **贝叶斯采样**。默认使用 4 条链和随机种子 2026，每链预热 1000 步，随后保留 2000 步。调整保留步数后，预热步数取其一半并向下取整。

常规单相模式采样已释放的晶格比例、统一展宽和 Qdamp。**人工模式**采样当前单相或多相模型的独立变量。先从训练区选取靠近 π/Qmax 间隔网格的观测点，重算拟合点的完整导数 J，采用残差 e − J(x − x₀) 的局部线性近似。抽稀前后均需满列秩，精修必须已收敛。固定项与关联目标不作为独立样本列。

有效边界内采用均匀先验，噪声方差先验为逆伽马分布，形状参数 1，尺度参数为抽稀后训练观测平方和的 0.0001 倍。积分消去噪声方差后按 Student 型核在有效区间内采样。即便精修选用稳健损失，此处也按局部等方差高斯误差建模。可在导出的 `manual_bayes_design.csv` 复核节点、观测、计算和导数。强非线性、多解、零阻尼或触边时应另外检验敏感性。参考[人工模式源码](../src/manual_bayes.py)。

人工模式采用有界逐坐标切片采样。每次随机排列独立参数，将当前等密度切片与参数允许区间相交，在交集内更新参数。无其他变量随动的 Qdamp 按平方展开，设计矩阵相应列为 `dG_d_qdamp_squared`，等于 −r²Gcalc/2。切片抽样仍对物理量 Qdamp 均匀取值，保持原单位和先验。由此可保留低阻尼附近的响应。导数仅在拟合点计算一次。

## 阅读结果

1. 检查各参数的四条轨迹。若链长期分离、停滞或贴近边界，先检查初值、参数约束及模型。链能互相覆盖但有效样本量不足时，增加保留步数并换种子复算。
2. 检查下表中的诊断量。阈值判断使用未取整的数值。通过检查只能说明暂未检出相应采样问题。
3. 报告中位数及 95% 等尾条件可信区间。若报告后验均值，另列均值的蒙特卡洛标准误（MCSE）。模型选择、背景和标定误差未纳入这些区间。延长采样可以降低 MCSE，无法增加实验的空间分辨率。

| posterior.csv 字段 | 含义与处理 |
| --- | --- |
| `parameter` | Ratio 无量纲，Width 单位 Å，Qdamp 单位 Å⁻¹ |
| `p025`、`median`、`p975` | 所有保留值的 2.5%、50%、97.5% 分位数 |
| `split_Rhat`、`rank_normalized_Rhat`、`folded_Rhat` | 传统分链、秩归一化分链和折叠分链统计量，后两项分别关注位置与离散程度 |
| `max_rank_folded_Rhat` | 后两项的较大值，建议低于 1.01 |
| `ess_bulk` | 秩归一化后的主体有效样本量（ESS），四链合计建议至少 400 |
| `ess_q05`、`ess_q95`、`ess_tail` | 5% 与 95% 分位指示量的 ESS 和两者的最小值，最小值建议至少 400。该检查不直接评估 2.5% 与 97.5% 端点误差 |
| `posterior_mean`、`posterior_sd`、`ess_mean`、`mcse_mean` | 后验均值、样本标准差、原量纲均值的 ESS 和 MCSE。MCSE 与参数同单位，应与报告所需的小数位比较 |
| `diagnostic_status` | `ok` 表示通过初筛。其余值列出触发项，多项由竖线分隔。无法估计的数值留空 |

`chain_acceptance.csv` 在常规模式记录每链接受率，在人工模式记录每轮至少有一项更新的比例 `move_fraction`。切片更新率通常接近 100%，仍需独立核对 R̂ 和 ESS。任一链低于 5% 时程序提示 `acceptance`，该阈值仅作排查提示。若有整条链停滞，相应参数的 ESS 和 MCSE 留空。`result.json` 的 `sampling_diagnostics` 记录总体状态、逐参数提示、保留样本总数和 ESS 提示线。

## 估计方法

采用 [Vehtari 等的秩归一化分链诊断](https://doi.org/10.1214/20-BA1221)。每条链分成前后两半，长度为奇数时仅在分链统计中去掉中间值。合并后对并列观测取平均秩，折叠统计量先取与全部保留值中位数的绝对偏差。主体与尾部阈值采用 [Stan 的每链约 100 个有效样本建议](https://mc-stan.org/rstan/reference/Rhat.html)，按原链条数计算。

设分链数为 $M$，每条分链长 $N$，链内样本方差的均值为 $W$，分链均值的样本方差为 $V_b$。按 [Stan 多链自相关估计](https://mc-stan.org/docs/reference-manual/analysis.html) 用零填充 FFT 求各链自协方差的均值 $\bar\gamma_t$，分母固定为 $N$。

$$
\widehat V = (1-1/N) W + V_b,\qquad
\hat\rho_0 = 1,\qquad
\hat\rho_t = 1 - (W-\bar\gamma_t)/\widehat V \quad (t>0).
$$

自相关从零滞后起两两相加。遇首个非正和时截断，对其前完整配对取累计最小值 $P_j$。令 $S=MN$，按下式估算有效样本量。负相关可使 ESS 超过保留步数。

$$
\mathrm{ESS}=\frac{S}{\max\left(2\sum_j P_j-1,\;1/\log_{10} S\right)}.
$$

主体 ESS 使用秩正态分数，尾部使用相应经验分位点以下或等于该点的指示量。[均值 MCSE](https://mc-stan.org/posterior/reference/mcse_mean.html) 使用全部保留样本的标准差除以原量纲均值 ESS 的平方根。分链舍入、配对截断及停滞处理可使结果与其他实现略有差异。

## 复算

在项目根目录运行以下命令，目标目录需尚未创建。

```sh
python src/verify_demo.py --out check-ni
```

下例读取保留步并复算各参数诊断。实验数据可将目录改为本次贝叶斯输出目录，保留 `settings.json` 以核对种子与分析条件。

```python
from pathlib import Path
import numpy as np
from chain_diagnostics import diagnostics, efficiency, sampling_flags

folder = Path("check-ni/bayes")
def read(name):
    return np.loadtxt(folder / name, delimiter=",", skiprows=1, encoding="utf-8-sig")

rows = read("draws.csv")
accept = read("chain_acceptance.csv")[:, 1]
chains = rows[:, 2:].reshape(len(accept), -1, rows.shape[1] - 2)
rhat = diagnostics(chains)[-1]
est = efficiency(chains)
print(rhat, est, sampling_flags(rhat, est, accept))
```
