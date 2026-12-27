# Kailong PDF 实操指南

[返回首页](../README.md) · [完整操作手册](Kailong-Manual-zh-CN.pdf) · [方法与验证](Kailong-PDF.pdf)

第一次使用先完成两次练习。第一次用 Ni 合成谱找回已知晶格常数。第二次用另一组配套模拟数据检验第一近邻距离。两次练习都使用软件自带数据，无需 ASE。

[安装与自检](#安装与自检) · [第一次精修](#从合成谱找回晶格常数) · [第二次精修](#单独精修第一近邻) · [导入自己的数据](#导入自己的数据) · [保存与复算](#保存与复算) · [常见问题](#常见问题)

## 安装与自检

| 准备项 | 用途 | 何时需要 |
| --- | --- | --- |
| Windows x64 与 Kailong Windows ZIP | 桌面窗口和命令行 | 日常操作 |
| [GSAS-II 的 Windows 安装环境](https://advancedphotonsource.github.io/GSAS-II-tutorials/install.html) | Python、图形界面、晶体对称性和散射因子模块 | 启动前 |
| 已安装 ASE 的 Python | 超胞、三维缺陷及 P2 几何微调 | 使用 ASE 功能时 |
| 实验曲线和对应结构 | 拟合自己的样品 | 做完示例后 |

**先启动一次 GSAS-II，确认能正常打开。** 将 `Kailong-PDF-4.0.0rc1-windows-x64.zip` 解压到有写权限的文件夹。进入能同时看到 `Kailong.exe`、`kailong.cmd`、`docs` 和 `example` 的那一层。双击 `Kailong.exe`。若下载的是源码包，用 `kailong.cmd` 启动。

### 启动器找不到 GSAS-II 时

在该文件夹的资源管理器地址栏输入 `powershell` 并回车。执行环境检查。

```powershell
.\kailong.cmd --doctor
```

看到 `[OK] GSAS-II + Kailong solver` 且没有 `[FAILED]`，即可继续。仅提示 `[optional] ASE not configured` 不影响以下练习。运行时使用当前电脑的 GSAS-II 环境，无需将整个 GSAS-II 复制进软件目录。

若提示设置 `KAILONG_GSAS`，找到同时含有 `python.exe`、`pythonw.exe` 和 `GSAS-II` 子目录的文件夹。把下方路径换成实际位置，在**同一 PowerShell 窗口**运行。

```powershell
$env:KAILONG_GSAS = 'C:\GSAS-II\App'
.\kailong.cmd --doctor
.\kailong.cmd
```

如需 ASE，按 **Ctrl+Shift+M** 在建模窗口选择“设置环境”，指向可导入 ASE 的 `python.exe`。也可在启动前设置 `$env:KAILONG_ASE`。前者选择解释器文件，GSAS-II 的变量填写目录。参见[已验证的桌面依赖](../requirements.txt)与[ASE 依赖](../requirements-ase.txt)。

## 从合成谱找回晶格常数

**问题**　起始 CIF 给出的 Ni 晶胞偏小，能否从一条 G(r) 曲线中找回生成它的晶格常数？

1. 打开软件。若当前工程没有默认示例，选择 **数据 → 添加 Ni 模拟谱**。选中左侧的 **Ni · 合成示例**。
2. 按 **F5** 预览。记录当前峰位，特别是较大 r 处的偏差。此时只计算初始曲线。
3. 保持默认参数，按 **F9**。查看计算曲线是否更接近观测点，检查下方的晶格常数、Rw 和差值曲线。
4. 按 **Ctrl+S** 保存为 `Ni-baseline.klproj`，再按 **Ctrl+E** 导出当前曲线 CSV。

![单相 Ni 的常规精修窗口](desktop.png)

| 检查项 | 起始或模拟设定 | 本版参考结果 |
| --- | --- | --- |
| 晶格常数 a | 起始 3.510 Å，生成信号时为 3.55212 Å | 约 3.55211 Å |
| 基础宽度 σ | 0.085 Å | 约 0.08505 Å |
| Qdamp | 0.032 Å⁻¹ | 约 0.03195 Å⁻¹ |
| PDF Rw | 合成数据含噪声及异常点 | 约 2.31% |

**如何读图**　晶格常数会成比例地改变原子间距。若偏差随 r 增大而增大，先检查晶胞尺度和横轴标定。若峰位已经对齐但峰宽不同，再检查展宽参数。常规模式按比例缩放晶胞，调整轴比、分数坐标和占位需进入 **Ctrl+R** 人工精修。

以上数值用于核对指定的合成谱及默认设置。实验样品的可接受误差取决于数据质量、拟合区间和结构模型。

## 单独精修第一近邻

**问题**　面心立方 Ni 的最近邻距离按平均结构是 a/√2。代入第一次练习的晶格常数，约为 2.512 Å。让这一壳独立改变后，拟合距离会偏离多少？

### 先保留平均结构对照

1. 选择 **数据 → 添加 Ni 联合模拟谱**。这条示例自带 Bragg 数据，起始 a 为 3.548 Å，与上一条示例不同。
2. 按 **Ctrl+J**，检查两个数据域和默认 Bragg 权重 0.5。在联合窗口按 **F9**。
3. 记下两域的全段误差。本版合成对照约为 PDF Rw 2.31%、Bragg Rwp 3.63%。在“参数与诊断”查看是否有参数触界。关闭结果窗口。

![Ni 联合模拟谱的 PDF 与 Bragg 曲线及残差](joint-results.png)

### 再单独放开一组原子对

1. 保持选中同一组 Ni 联合数据，按 **Ctrl+L**。选择晶相 `p1`，查找两端均为 `Ni1` 的最短距离行。点击表格行或在曲线上定位最近壳。
2. 点击 **加入所选壳**。保留“中心 r₀”和“标准差 σ”的默认精修勾选，检查距离区间只覆盖第一壳。点击 **检查配对 → 应用到联合模型**。
3. 返回联合窗口后按 **F9**。如先按了 **F5**，看完预览后用 **Ctrl+J** 回到联合设置再精修。
4. 按 **Ctrl+Shift+J** 打开历史。对比两轮误差，进入 **局部配位**。本例第一壳应有 **12 个近邻**，局部中心约 **2.512 Å**。再核对“参数与诊断”中的上下限和收敛状态。

![第一壳中心、基础宽度、配位数与平均结构键角](local-results.png)

**怎样判断是否需要局部参数**　如果精修中心与 a/√2 接近，增加自由度后留出区也没有改善，可保留较简单的平均结构。对实验谱，可先固定宽度，只释放中心，再放开宽度。联动多个壳时，在同类字段填写相同共享组名，保持初值、上下限和释放状态一致。

“对照平均结构”显示其他参数固定时撤除局部修正的曲线。前面单独拟合的第一轮才是重新优化后的基线。局部中心只改变 PDF 的径向贡献。角度由平均几何推算，局部参数另存于结果表与配置文件。

## 导入自己的数据

### 先判断手里的文件

| 手上的数据 | 准备与操作 |
| --- | --- |
| 已约化的 G(r) | 准备对应 CIF、探针、Qmin、Qmax 和原始窗函数。横轴 r 用 Å。只改 Qmax 无法从 G(r) 找回未测到的信息。 |
| 已校正、未加窗的 S(Q) 或 F(Q) | 核对 Q 单位、信号类型和可用 Q 区间，在“转换预览”中选择窗函数，避免重复加窗。 |
| 原始 XRD、同步辐射计数或探测器图像 | 先根据实验完成积分、背景处理、散射校正和归一化。仅有 I(Q) 时可检查或导出曲线。 |
| GPPD Bank 2 的 TOF 数据 | 配合该次实验的标定 PRM。缺少完整校正时，相对 G* 可用于同批条件比较，不能据此定量绝对配位数。 |
| 另有配套 Bragg 谱 | 先把 PDF 加入工程，再用 **Ctrl+J** 载入同一样品、同一探针的衍射谱。可选已校正的 d、Q 强度或经标定的固定角中子 TOF 谱。 |

### 用随包文件演练一次导入

按 **Ctrl+N** 新建工程，再按 **Ctrl+I**。以下参数只适用于这一条随包示例。

| 界面字段 | 填写内容 |
| --- | --- |
| 选择文件 | [example/synthetic_Ni.gr](../example/synthetic_Ni.gr) |
| 辐射类型与列 | X 射线，第 1 列为 r（Å），第 2 列为 G(r) |
| Q 与 r 范围 | Q 为 0.75–20 Å⁻¹，r 为 1.5–16 Å |
| Q 窗函数 | 矩形窗 |
| 结构 CIF | [example/synthetic_Ni.cif](../example/synthetic_Ni.cif) |

点击 **转换预览**，检查曲线、单位与范围，再点 **加入工程**。按 **Ctrl+K** 检查结构，按 **F5** 和 **F9** 复算。换成实验数据时，逐项改回实际处理条件。图中为导入窗口示意，实际填写以上表或本次实验记录为准。

![导入窗口中的横轴、信号类型、探针、窗函数和结构文件位置](import.png)

**CIF 选择**　多结构文件可选择数据块。需要有效晶胞、坐标、对称性和相应散射因子。非标准轴向或原点应提供实际对称操作。磁性或调制结构需先准备适合核散射计算的三维模型。按 **Ctrl+R** 添加其他相，分别检查各相贡献。相的拟合尺度不能直接当作质量分数。

### 其他适合练习的模型

| 选择“数据”菜单中的示例 | 怎样开始 | 适合练习 |
| --- | --- | --- |
| 添加 Ni + Fe 双相模拟谱 | **Ctrl+R**，按相设置参数，再预览与精修 | 独立尺度、晶胞和相间约束 |
| 添加 P2 中子模拟谱 | 先按 **F9**，再用 **Shift+F9** | 比较 Mn–O 和 Mg–O。检验同一 Mn–O 是否分裂需另做[分峰检验](split-validation.md) |
| 添加非晶 Ar 模拟谱 | **Ctrl+B** 检查初模并开始计算，**Ctrl+Shift+B** 查看历史 | [距离约束、三维近邻与不同随机种子](box40.md) |

## 保存与复算

| 需要保留的内容 | 入口 |
| --- | --- |
| 再次打开并继续精修 | **Ctrl+S** 保存 `.klproj`，**Ctrl+O** 打开，**Ctrl+Shift+S** 另存分支 |
| 常规或人工精修曲线与图谱 | **Ctrl+E** 导出当前 CSV，或用“导出”菜单保存 PNG、SVG 和完整结果 |
| 局部原子对及联合精修 | **Ctrl+Shift+J** 选择历史轮次，点击“导出整套结果”。根据设置查看 `local_pairs.csv`、`angles.csv`、`parameters.csv` 和 `diagnostics.json` |
| 显式原子盒 | **Ctrl+Shift+B**，保存最佳 CIF/XYZ、计算轨迹与位移表 |

**可选的命令行练习**　以下命令在软件根目录执行。输出目录由程序创建，重跑时换一个新名称。

```powershell
.\kailong.cmd fit --gr example/synthetic_Ni.gr --cif example/synthetic_Ni.cif --probe xray --qmin 0.75 --qmax 20 --rmin 1.5 --rmax 16 --window rectangle --out output/from-file
.\kailong.cmd joint init --demo joint --out output/start
.\kailong.cmd joint run --config output/start/config.json --out output/average
.\kailong.cmd joint catalog --config output/average/config.json --radius 4
.\kailong.cmd joint run --config output/average/config.json --pair p1:Ni1:Ni1:1 --out output/local
```

打开 `output/local/project.klproj`，按 **Ctrl+Shift+J** 在两次计算之间切换。最后一个命令中的 `p1:Ni1:Ni1:1` 依次指定晶相、两个位点和该位点对的第几壳。使用自己的 CIF 时按 `catalog` 列出的标签替换。更多参数见[自动化接口](joint-api.md)。

## 常见问题

| 现象 | 先检查什么 |
| --- | --- |
| 解压后没有 Kailong.exe | 核对是否下载了源码包。源码包用 `kailong.cmd`，Windows 包需完整解压。 |
| 双击后窗口消失 | 在软件目录从 PowerShell 运行 `.\kailong.cmd --doctor` 和 `.\kailong.cmd`，根据输出检查解释器路径和所缺模块。 |
| 无法“加入工程” | 核对探针、信号类型、列和 CIF。确认“转换预览”能给出 G(r)，原始强度还需校正。 |
| 选不到某个原子对 | 检查晶相、两端位点和距离范围。重复命中的壳需调整区间。超过 350 个独立位点时用平均晶胞选壳，或转到显式原子盒。 |
| 刚精修过，主图却没有显示联合结果 | 主窗口、联合模型和原子盒分别保留历史。联合结果按 **Ctrl+Shift+J**，原子盒按 **Ctrl+Shift+B**。 |
| Rw 下降，中心或宽度总停在上下限 | 回到上一轮，固定一个相关参数，改变初值并比较同一留出区。报告触界项，不将边界值作为精确测量结果。 |

[返回首页](../README.md) · [完整实验与操作说明](Kailong-Manual-zh-CN.pdf) · [参考数值](synthetic-reference.json)
