# 相关项目与方法定位

比较对象均来自公开仓库与方法文档。这里按研究任务比较功能，未开展跨软件精度或速度排名。

| 研究任务 | 相关项目 | 项目公开的能力 | 与 Kailong 对照时应关注什么 |
| --- | --- | --- | --- |
| PDF 结构精修 | [PDFgui](https://github.com/diffpy/diffpy.pdfgui) 与 [PDFfit2](https://github.com/diffpy/diffpy.pdffit2) | 以图形界面和底层精修引擎进行实空间结构拟合 | 核对散射权重、仪器函数、峰宽模型与自由度。Kailong 常规 F9 提供单相基线，Ctrl+R 可逐项释放位点、晶轴和多相变量 |
| 衍射与晶体学 | [GSAS-II](https://github.com/AdvancedPhotonSource/GSAS-II) | 衍射、总散射处理及结构表征 | Kailong 调用其晶体学和散射因子模块。独立求解器的效果需在相同模型下检验 |
| PDF 峰提取 | [SrMise](https://github.com/diffpy/diffpy.srmise) | [多模型峰提取](https://www.diffpy.org/diffpy.srmise/tutorial/multimodel-known-uncertainties.html)及信息准则比较 | 最接近第一壳分峰问题。Kailong 预设单峰、等权双峰及连续分布，另检验模拟注入的误报和回收 |
| 多数据集建模 | [SrFit](https://github.com/diffpy/diffpy.srfit) | 用 Python 组织多个模型、约束和数据集 | SrFit 便于自定义，Kailong 将可比性检查、预设联合模式和残差分析放在桌面流程中 |
| 正向散射计算 | [DebyeCalculator](https://github.com/FrederikLizakJohansen/DebyeCalculator) | CPU 或 GPU 上向量化 Debye 计算 | 可作为独立前向计算对照。比较前对齐有限尺寸、归一化与窗口 |
| 无序结构拟合 | [TorchDisorder](https://github.com/Feugmo-Group/torchdisorder) 与 [fullrmc](https://github.com/bachiraoun/fullrmc) | 可微散射优化与反向蒙特卡洛构型探索。参见 [fullrmc PDF 约束](https://github.com/bachiraoun/fullrmc/blob/master/Constraints/PairDistributionConstraints.py) | 比较可用的配位约束、构型集合和计算代价。Kailong 的小规模候选仅作探索 |
| 中子数据约化 | [Mantid Total Scattering](https://github.com/neutrons/mantid_total_scattering) | 在 Mantid 框架内进行总散射数据约化 | 属于上游工具。同批相对规约不能取代仪器相关校正 |

## 哪些方法体现了近期进展

**算术张量几何。** [OpenAI 预印本](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) 的 `thm:robust-cut-rank` 是秩预算的公式来源。令共享 Q 索引有 d 个，对角掩码省略 m 项，令 ε = √(m/d)。在 b = 0、可整除误差项为零的特例下，用该下界筛选允许的 m。求解器还单独检查按核列范数和导数行范数估计的贡献。后一个检查是工程设计，不属于该定理。对角掩码的实际切分秩就是 d − m，公式给出的下界可能更保守。对精修稳定性的独立增益仍需消融试验。

**Fisher 几何。** [Wang 关于超胞 PDF 精修的预印本](https://arxiv.org/abs/2610.14597) 讨论矩阵自由更新。Kailong 采用导数与向量的乘积，配合约束和阻尼在位移参数空间迭代。相似的计算思想不代表代码和基准一致。

**采样诊断。** [Vehtari 等人的改进 R̂](https://doi.org/10.1214/20-BA1221) 通过秩归一化和折叠诊断检查分布位置与尺度。参考 [Stan posterior](https://mc-stan.org/posterior/reference/rhat.html) 与 [ArviZ 的秩变换约定](https://python.arviz.org/en/v0.20.0/_modules/arviz/stats/diagnostics.html)。Kailong 采用四条顺序运行的链，标出 R̂ ≥ 1.01 或任一链接受率低于 5% 的情况。后者是本程序的经验提示。3.3 同时报告主体及尾部有效样本数与均值抽样误差，见[计算说明](diagnostics.md)。完整模型误差传播仍待补充。

## 可复核的对照

1. 在相同输入上统一 Q、r、窗、权重和拟合参数。先检查计算曲线及其残差，再比较执行时间。
2. 对分峰采用有真值的单峰、连续分布和离散双峰，在不同噪声下分别记录误报率、正确回收率及区间。
3. 先确定留出段再调参。对同一谱使用多个处理窗可检查敏感性，独立样品验证仍需新的数据。

## 仓库组织参考

| 公开仓库 | 可见的项目文件 | Kailong 中对应的材料 |
| --- | --- | --- |
| [PDFgui](https://github.com/diffpy/diffpy.pdfgui) 与 [SrFit](https://github.com/diffpy/diffpy.srfit) | 文档、测试、环境、作者、更新记录、工作流 | [用户手册](Kailong-Manual-zh-CN.pdf)、[依赖](../requirements.txt)、[作者](../AUTHORS.md)、[更新](../CHANGELOG.md)、[测试](testing.md) |
| [SrMise](https://github.com/diffpy/diffpy.srmise) | 数值方法说明、文档和测试 | [第一壳检验](split-validation.md)、[已知真值对照](../tests/test_split.py) |
| [DebyeCalculator](https://github.com/FrederikLizakJohansen/DebyeCalculator) | Demo 与 Benchmark 笔记本、引用文件 | [演示](../notebooks/Demo.ipynb)、[模型对照](../notebooks/Benchmark.ipynb)、[CITATION.cff](../CITATION.cff) |
| [TorchDisorder](https://github.com/Feugmo-Group/torchdisorder) | 教程、示例、脚本和研究路线图 | [示例](../example)、[路线图](../ROADMAP.md)、[脚本与打包](release.md) |
| [GSAS-II](https://github.com/AdvancedPhotonSource/GSAS-II/tree/main/.github/workflows) | 面向不同运行环境的检查流程 | [数值 CI](../.github/workflows/numerics.yml) 及本地 [Windows 界面验收](../tests/ui/ui_smoke.py) |

Kailong 按 GSAS-II 运行时组织，当前使用源代码直接启动和 Windows 启动器。这里列出的是交付方式和可复核证据。各项目算法、授权条款和适用范围分别以原仓库为准。
