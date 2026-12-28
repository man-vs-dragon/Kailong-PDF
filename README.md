# Kailong PDF · 1.0.0

**从总散射数据精修局部结构，比较原子间距与平均晶胞。**

[English](README.en.md) · [新手实操指南](docs/quickstart.zh-CN.md) · [图解操作手册](docs/Kailong-Manual-zh-CN.pdf) · [方法与验证](docs/Kailong-PDF.pdf) · [版本说明](RELEASE_NOTES.md)

Kailong PDF 是面向材料研究的 Windows 桌面软件。这里的 PDF 指原子对分布函数（Pair Distribution Function）。导入一条实验曲线和晶体结构文件（CIF），就可以比较观测谱与计算谱，逐步调整晶胞、原子位置和占位率，再选择某一组原子对，检验其近邻距离或峰宽是否偏离平均结构的预测。

如果另有同一样品的 Bragg 衍射谱，可以让两组数据共同约束平均结构，并分别检查拟合残差。需要批量处理时，命令行可以读取桌面工程和参数配置。

![Ni 合成示例精修后的工作台。左侧管理数据，中间比较观测、计算与差值，右侧设置参数，底部查看结果。](docs/desktop.png)

## 下载与第一次运行

**Windows x64 · 中文界面 · 需要本机安装 GSAS-II · ASE 可选**

1. 在本仓库的 **Releases** 按版本找到正式版 `v1.0.0`，从 **Assets** 下载 `Kailong-PDF-1.0.0-windows-x64.zip`。需要开发或查阅源码时可直接下载 GitHub 自带的 Source code 归档。
2. 确认 [GSAS-II](https://advancedphotonsource.github.io/GSAS-II-tutorials/install.html) 可以启动。Kailong 使用其 Python 环境和晶体学模块。完整解压 Windows 包，保留所有子目录，双击 `Kailong.exe`。若提示找不到环境，请看[安装与自检](docs/quickstart.zh-CN.md#安装与自检)。
3. 在默认的 **Ni · 合成示例** 按 **F5** 预览，再按 **F9** 精修。参考结果为晶格常数 **a ≈ 3.55211 Å**、**Rw ≈ 2.31%**。这些值只用于核对该示例。按 **Ctrl+S** 保存工程。

首次使用无需准备自己的实验数据。按 **F1** 查看快速帮助，按 **Ctrl+F1** 打开离线手册。

## 根据研究问题选择入口

| 研究问题 | 操作 | 重点查看 |
| --- | --- | --- |
| 哪些晶胞、坐标或占位率可以独立变化？ | **Ctrl+R** 人工精修 | 对称性约束、参数关联、触界项和各相贡献 |
| 某一配位壳的键长和宽度需要独立精修吗？ | **Ctrl+L** 选相、位点和距离壳 | 起始距离、局部中心、基础 σ 和留出误差 |
| 短程结构与长程有序能否由同一个晶体模型解释？ | **Ctrl+J** 联合精修，**Ctrl+Shift+J** 看历史 | PDF Rw、Bragg Rwp、两域残差及权重 |
| 缺陷如何改变近邻分布？ | **Ctrl+Shift+M** 打开 [ASE 建模](docs/ase40.md) | 超胞、空位、替位、局部位移和实际组成 |
| 怎样拟合显式无序构型？ | **Ctrl+B** [原子盒精修](docs/box40.md)，**Ctrl+Shift+B** 看历史 | 初模与最佳构型、原子间距、试移轨迹 |
| 新参数是否有足够的数据支持？ | **F4** 高级分析，在适用模型中做采样或检验 | [采样诊断](docs/diagnostics.md)、[分峰检验](docs/split-validation.md)和留出区间 |

### 一个可以直接尝试的问题

面心立方 Ni 的第一近邻距离由平均晶胞预测为 **a/√2**。取上面的 a，得到约 **2.512 Å**。选择“数据 → 添加 Ni 联合模拟谱”，用 **Ctrl+L** 选 Ni1–Ni1 的第一壳，再检查独立精修出的距离与这个预测相差多少。[按步骤操作](docs/quickstart.zh-CN.md#单独精修第一近邻)

![Ni 合成数据的局部配位结果，显示第一壳距离、配位数和由平均结构推算的键角。](docs/local-results.png)

局部中心和宽度的调整仅作用于所选原子对的 PDF 信号。导出 CIF 与 Bragg 计算仍使用平均晶体几何。即使 Rw 下降，也需要核对参数是否触界，以及新模型能否预测未参与拟合的数据。

## 换成自己的数据

- **已有 G(r)**　准备对应 CIF、探针类型、生成 G(r) 时的 Q 范围和窗函数。按 **Ctrl+N** 新建工程，再按 **Ctrl+I** 导入。
- **已有 S(Q) 或 F(Q)**　使用完成校正且未加窗的曲线，核对列与单位，再转换预览。X 射线和中子使用各自的散射权重，电子散射采用运动学近似。
- **只有原始强度或探测器图像**　先完成相应实验校正与归一化。普通 XRD 强度不能直接作为 G(r)。如有配套 PDF，可在联合窗口单独导入适用的 Bragg 谱。

[数据准备与常见问题](docs/quickstart.zh-CN.md) · [CIF、混占与三维缺陷](docs/ase40.md) · [联合精修与适用范围](docs/joint-api.md)

## 用命令行复现

在解压后含 `kailong.cmd` 的目录打开 PowerShell。每次运行指定一个尚不存在的输出目录。

```powershell
.\kailong.cmd --doctor
.\kailong.cmd fit --demo ni --out output/ni
```

也可以在 Windows 或 Linux 的 Python 环境（如 GSAS-II 所在环境）中直接用 `pip` 安装：

```bash
pip install .            # 仅命令行与核心数值模块（另可加 [io]、[cif]、[gui]、[ase]、[all]）
kailong --doctor
kailong-gui              # 需要 wxPython / matplotlib
```

若 GSAS-II 安装在非默认目录，可设置环境变量 `KAILONG_GSAS` 指向其安装目录。

用桌面打开 `output/ni/project.klproj`，或从 `output/ni/summary.json` 读取结果。脚本和本地智能体可通过 [人工精修接口](docs/manual-api.md)、[原子对与联合接口](docs/joint-api.md)和[原子盒接口](docs/box40.md)分步执行。

## 进一步阅读

| 目的 | 资料 |
| --- | --- |
| 学习精修 | [30 页操作手册](docs/Kailong-Manual-zh-CN.pdf) · [Ni 精修与后验](notebooks/Demo.ipynb) · [P2 对照](notebooks/Benchmark.ipynb) |
| 复核算法 | [14 页方法讲义](docs/Kailong-PDF.pdf) · [相关方法与软件](docs/related-projects.md) · [合成数据生成](src/examples_synthetic.py) · [数值基准](docs/synthetic-reference.json) |
| 安装与开发 | [桌面依赖](requirements.txt) · [可选 ASE](requirements-ase.txt) · [测试方法](docs/testing.md) · [本地打包](docs/release.md) |
| 参与项目 | [贡献指南](CONTRIBUTING.md) · [行为准则](CODE_OF_CONDUCT.md) · [问题报告](SECURITY.md) · [路线图](ROADMAP.md) · [更新记录](CHANGELOG.md) |

## 引用与使用条款

引用软件时请注明 **Kailong PDF contributors，Kailong PDF 1.0.0**，并说明所用模型、探针、处理窗口与精修范围。仓库示例均为合成数据。当前版本采用[保留权利声明](LICENSE)。

[软件引用信息](CITATION.cff) · [署名](AUTHORS.md) · [第三方软件与致谢](THIRD_PARTY.md)
