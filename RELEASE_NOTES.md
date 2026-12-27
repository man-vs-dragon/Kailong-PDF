# Kailong PDF 4.0.0rc1

**Windows x64 预发布版 · 中文图形界面 · 支持 PowerShell 与 JSON 自动化**

Kailong PDF 用于 X 射线和中子总散射的原子对分布函数精修。4.0 可按晶相、位点与距离选择配位壳，独立或联动精修局部距离和宽度，并用配套 Bragg 谱约束平均晶体结构。

## 下载与启动

- 桌面用户下载 `Kailong-PDF-4.0.0rc1-windows-x64.zip`。开发者可下载 `Kailong-PDF-4.0.0rc1-source.zip`。`SHA256SUMS.txt` 对应这两个具名附件。
- 两个包都需要本机已安装 [Windows 版 GSAS-II](https://advancedphotonsource.github.io/GSAS-II-tutorials/install.html)。完整解压后，Windows 包双击 `Kailong.exe`，源码包运行 `kailong.cmd`。可在同一目录运行 `.\kailong.cmd --doctor` 检查环境。
- 打开默认 Ni 合成示例，按 F5 预览、F9 精修。参考晶格常数约为 3.55211 Å。自带练习见 `docs/quickstart.zh-CN.md`，完整手册按 Ctrl+F1 打开。

## 可以尝试的功能

- **Ctrl+L** 选择原子对、共享参数或排除互斥配对。**Ctrl+Shift+J** 对照局部中心、配位数及平均结构键角。
- **Ctrl+J** 联合精修 PDF 和 Bragg 谱。支持设置主晶向的相干尺寸和微应变，比较训练区与留出区误差。
- **Ctrl+Shift+M** 用可选的 ASE 环境创建超胞及缺陷。**Ctrl+B** 对显式周期原子盒做约束随机试移，**Ctrl+Shift+B** 检查三维近邻与计算历史。
- 多结构 CIF 选块、原子对检索和原子盒计算可通过命令行或 Python 接口复现。保留 3.5 工程的读取支持。

随包示例为合成数据。局部修正仅作用于 PDF，导出的平均晶胞与局部有效距离需分别报告。无序原子盒是一组约束下的候选构型。

## English

Kailong PDF 4.0.0rc1 is a Windows x64 release candidate for atomic pair distribution function refinement. Choose site pairs and distance shells, refine local distances and widths, constrain the average crystal structure with Bragg data, or fit a periodic atom box. A separate ASE environment enables supercell and defect editing.

Download the named **windows-x64.zip** asset for desktop use. Both archives require a working Windows GSAS-II installation. Extract the full archive and start `Kailong.exe` or `kailong.cmd`. Press F5 and F9 on the synthetic Ni example. See `README.en.md` for the English walkthrough. The interface and illustrated manuals are in Chinese.

**Kailong PDF contributors · 4.0.0rc1**

Use and redistribution terms are provided in `LICENSE` and `THIRD_PARTY.md`.
