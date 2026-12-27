# 联合精修命令行与智能体接口

`joint` 让脚本和桌面编辑器使用同一组晶体结构、微结构和仪器参数。可用单条 PDF 约束结构，也可加入同一样品的一条 Bragg 谱。`manual` 的结构模型、线性关联和晶体学约束在这里继续生效。多相模型中的所有相共用微结构参数。

## 从预览到续修

按 [环境说明](../README.md) 配置解释器，在含 `kailong.cmd` 的目录打开 PowerShell。每次写入一个新目录。下面的 Ni 合成示例从 a = 3.548 Å 起步，生成谱的设定值为 3.55212 Å。Bragg 谱采用高斯峰，因此将洛伦兹比例固定为零。

```powershell
.\kailong.cmd joint init --demo joint --weight 0.4 --set bragg_eta=0 --only p1.scale p1.a --exclude 4.4 5.5 --exclude-d 1.034 1.095 --out output/j35
.\kailong.cmd joint validate --config output/j35/config.json
.\kailong.cmd joint run --config output/j35/config.json --preview --out output/j35-preview
.\kailong.cmd joint run --config output/j35/config.json --out output/j35-cell
.\kailong.cmd joint run --config output/j35-cell/config.json --only p1.scale p1.a p1.sigma qdamp bragg_res --out output/j35-profile
.\kailong.cmd joint inspect --project output/j35-profile/project.klproj
```

第一轮只释放 PDF 尺度和两域共享的晶格常数。第二轮沿用第一轮的解、边界、留出区间和工程历史，增加 PDF 峰宽、阻尼和 Bragg 分辨宽度。预览从初始工程单独分支。可打开 `output/j35-profile/project.klproj` 检查两轮计算，原工程和普通精修历史保持不变。

在该合成例中，两域训练点分别为 670 和 2678。第二轮可回收 a ≈ 3.55211 Å，PDF 全段 Rw ≈ 2.31%，Bragg 全段 Rwp ≈ 3.63%。这些值用于检查命令是否执行正确。实验数据的误差受标定、统计噪声和模型适用性影响。

| 命令 | 输入和行为 |
| --- | --- |
| `joint schema` | 返回 `schema` 对象，已合并 [联合配置](joint.schema.json) 和 [人工参数表](manual.schema.json) 的 JSON Schema。用于离线生成界面及检查字段。 |
| `joint inspect` | `--project sample.klproj` 返回 `active` 和 `groups`，组号从 1 起。`runs` 指普通精修记录数，`joint_runs` 指联合记录数。 |
| `joint init` | `--demo joint/ni/p2/mix`、`--project` 或 `--gr` 任选其一，并给出 `--out`。`mix` 为 Ni + Fe。`--project` 默认读取活动组，也可用 `--group 2`。优先使用该组的联合配置，否则从当前模型建立初值。 |
| `joint validate` | `--config` 加本轮修改，校验结构、范围和数据。结果只返回到标准输出，正式运行须重传修改。 |
| `joint run` | `--config` 加 `--out` 计算并追加联合记录。`--preview` 保留自由项选择，按初值计算曲线。 |

`validate` 和 `run` 默认读取配置旁的 `project.klproj`。单独导出的配置请同时指定 `--project` 和目标 `--group`。配置中带有晶相 CIF 和已换算的 Bragg 数据，工程提供 PDF 观测数据及处理条件。换工程时应核对样品、测次、探针和量纲。

## 接入数据

- `init --gr` 的输入为两列 UTF-8 文本，依次为 r（Å）和已约化的 G(r)。条件和单位见 [人工精修输入](manual-api.md)。相对 G* 加 `--relative`。已有工程沿用工程的 PDF 区间和窗函数。
- `--bragg file.dat` 接受单调横轴、强度、可选正标准差。UTF-8 文本以空格或逗号分隔，注释以 `#` 开头。省略标准差时各点等权。`--axis d`（默认）、`q`、`tof` 分别使用 Å、Å⁻¹、μs。换算后 d 应严格递增，降序数据自动翻转。
- `--axis tof` 可用 `--calibration DIFC DIFA ZERO` 或 `--prm bank2.prm` 提供标定，省略时尝试沿用该组标定。GPPD Bank 2 按识别出的格式读取横轴。`--profile tof` 采用固定角中子 TOF 的 d⁴ 强度因子，`--profile d` 假设积分强度已经校正到与 m|F|² 成正比。默认 TOF 和 GPPD 使用 `tof`，其余使用 `d`。
- `--group-bragg` 恢复工程组的原配谱。`--detach-bragg` 移除本次配谱并设权重为 0。首次配谱默认 Bragg 权重 0.5 并释放 `bragg_res`、`bragg_eta`。替换配谱保留权重，重设 d 区间，清空原 d 留出段。
- `--dmin`、`--dmax` 限制 d 范围（Å）。`--exclude LO HI` 和 `--exclude-d LO HI` 分别替换 PDF r 与 Bragg d 留出段，可重复，包含端点。`--include-all` 和 `--include-all-d` 分别清空。每个已载入的域至少保留 25 个训练点。

```powershell
.\kailong.cmd joint init --gr example/synthetic_Ni.gr --cif example/synthetic_Ni.cif --probe xray --qmin 0.75 --qmax 20 --rmin 1.5 --rmax 16 --window rectangle --out output/j35-text
.\kailong.cmd joint init --project output/j35-profile/project.klproj --group 1 --weight 0 --include-all --include-all-d --out output/j35-pdf
```

`--weight w` 的范围为 0 ≤ w < 1，PDF 权重为 1 − w。设为 0 会自动固定继承的两个 Bragg 峰形参数，仍计算已配谱的曲线。即使预览或 `--freeze-all`，Bragg 每相非负尺度和切比雪夫背景仍按其训练区求解。`--background` 指定背景阶数 0–10。来自同一测次的两域有共同信息，两域留出误差只检查对应区间的预测表现。

## 控制结构和微结构

`init`、`validate` 和 `run` 共用以下编辑顺序。

1. 可用 `--manual-config` 传入 `manual init` 或 `manual run` 生成的完整 `config.json` 替换内层结构。先按 `--remove-phase p2` 删除附加相，再按 `--add-phase second.cif` 加相。两项均可重复。
2. `--patch edits.json` 合并局部修改。`manual` 接受[人工精修补丁](manual-api.md)中的字段。`micro` 按键名修改 `value`、`min`、`max` 和 `free`。顶层还可修改 `weight`、`background`、`dmin`、`dmax`、`exclude_d` 和 `elastic_gpa`。
3. `--set key=value` 可重复。`--only p1.a p1.scale strain_ab` 只释放列出的独立参数。`--freeze-all` 固定所有可编辑项，保留对称性和关联。结构标识读自 `manual.params`，微结构直接用 `strain_ab` 等键名。
4. 显式命令行的范围、权重、背景、`--loss linear` 或 `--loss soft_l1`、`--max-nfev`（5–500）等覆盖补丁。`--capacity` 设置 PDF 的 ATG 初始秩预算（50–100），100 使用完整导数。提交前检查 `validate` 返回的 `values`、`free`、`notes`、`n_pdf` 和 `n_bragg`。点数仅统计训练点。

将以下补丁存为 `edits.json`，在 P2 中子合成例上检查 Mn/Mg 互补占位及尺寸边界。示例值用于演示参数控制。

```json
{
  "manual": {
    "params": {
      "p1.Mn1.occ": {"value": 0.78, "min": 0.75, "max": 1.0, "free": true},
      "p1.Mg1.occ": {"tie": {"source": "p1.Mn1.occ", "factor": -1.0, "offset": 1.0}}
    }
  },
  "micro": {
    "size_ab": {"min": 30, "value": 150, "max": 1000, "free": true},
    "strain_ab": {"value": 0.001, "free": false}
  }
}
```

```powershell
.\kailong.cmd joint init --demo p2 --freeze-all --out output/j35-p2
.\kailong.cmd joint validate --config output/j35-p2/config.json --patch edits.json --set p1.scale=0.2
```

| 参数 | 含义与限制 |
| --- | --- |
| `qbroad`、`delta1`、`delta2` | PDF 相对展宽和两种相关运动项（Å、Å²）。两个相关运动项至多启用一个，另一个固定为 0。 |
| `size_ab`、`size_c` | 面内和沿 c 的有效相干直径（Å）。固定为 0 表示无限大，释放须给正初值和正下限。 |
| `strain_ab`、`strain_c` | 两方向均方根微应变，0.001 表示 0.1%。先用标准样约束仪器宽度。`--elastic-gpa` 取 0–1000，0 关闭换算，正模量仅估算应力量级，不能判断拉压方向。 |
| `fault`、`layer_step` | 仅作用于 PDF 的跨层配准衰减。每层失配概率 0–0.5，晶胞层数为固定正整数。该近似参数不能直接充当实测层错率。 |
| `bragg_res`、`bragg_eta` | Bragg 相对标准差和伪 Voigt 的洛伦兹比例。仅当 Bragg 权重大于 0 时可释放。 |
| `p2_local` | P2 近邻模型固定开关，0 关闭，1 开启。默认关闭，不能通过 `--only` 释放。 |
| `mn_o`、`mg_o`、`mo_sigma` | Mn–O、Mg–O 有效中心和共用配对标准差（Å）。三项下限均须大于零，只在 `p2_local=1` 时生效。 |

### 可选的 P2 第一配位壳

本模式适用于固定 Na₀.₆₇Mg₀.₂₅Mn₀.₇₅O₂ 占位的单相 P2 中子数据，要求五个独立位点的六方常规晶胞。只在 PDF 中排除同层最近 Na–Na 配对，分别设定 Mn–O、Mg–O 的中心和两者共用的标准差。Bragg 保留平均结构。两种原子对的中心差不能证明 Mn–O 本身分裂。

沿用上文的 `output/j35-p2`，保留原始组成，无需加载修改占位的 `edits.json`。同时释放整体展宽、阻尼和两个 Na 位点的 Uiso，避免第一壳宽度吸收全谱的展宽偏差。先预览，再从其配置续修。最后一条命令检查关闭开关时，继承的三个局部参数是否已固定。

```powershell
.\kailong.cmd joint run --config output/j35-p2/config.json --set p2_local=1 --set p1.scale=0.2 --set p1.sigma=0.15 --set qdamp=0.04 --only p1.scale p1.sigma qdamp mn_o mg_o mo_sigma p1.Na1.uiso p1.Na2.uiso --preview --out output/j35-local
.\kailong.cmd joint run --config output/j35-local/config.json --out output/j35-local-fit
.\kailong.cmd joint validate --config output/j35-local-fit/config.json --set p2_local=0
```

该合成谱生成时设定的 Mn–O、Mg–O 中心及标准差分别为 1.91、2.06 和 0.078 Å。按上述步骤可得到约 1.910、2.063 和 0.078 Å。实测数据需独立检查约束、参数相关性和留出表现。

## 读取结果

进入 `joint` 后，除帮助外标准输出为一个 UTF-8 JSON 对象。成功返回 `ok=true` 和退出码 0。命令参数错误返回 2，执行错误返回 1，检查 `code` 和 `error`。若解释器没有启动，先检查 `kailong.cmd --doctor`。智能体可使用[人工接口的 Python 调用方式](manual-api.md)，子命令换为 `joint`。

- `summary.json` 与成功响应一致。`config.json` 含下一轮的初值，`project.klproj` 含全部组和历史。`fit/config.json` 保存本轮实际输入。
- `fit/pdf_profile.csv` 给出 PDF 曲线。有配谱时另查 `fit/bragg_profile.csv` 和 `fit/reflections.csv`。`fit/parameters.csv`、`fit/diagnostics.json`、`fit/atg_steps.json` 和各相 `refined_p1.cif` 等供复核。
- 正式精修先查 `preview`、`converged`、`bounds`、`rank`、`condition`、`notes`。PDF 全段、训练段、留出段依次为 `pdf_rw`、`pdf_train`、`pdf_holdout`。Bragg 对应 `bragg_rwp`、`bragg_train`、`bragg_holdout`。以上残差用百分数表示。无配谱或无留出时对应项为 `null`。比较模型时保持数据、区间和权重相同，结合参数触边与留出误差判断。

两域都有数据时，`joint_score` 等于 √[(1 − w) × pdf_train² + w × bragg_train²]，只用训练点计算。`soft_l1` 改变优化时的损失，汇报仍采用上述二范数。可用各 `profile.csv` 的 `train` 列选择点，按 `100 × norm(diff / sd) / norm(obs / sd)` 独立复核分域指标。PDF 取 sd = 1。

## 自选原子对和各向异性

```powershell
.\kailong.cmd joint init --demo ni --out select
.\kailong.cmd joint catalog --config select/config.json --radius 5
.\kailong.cmd joint validate --config select/config.json --pair p1:Ni1:Ni1:1 --direction 1 1 0 --only p1.scale p1.a pair1.center
.\kailong.cmd joint run --config select/config.json --pair p1:Ni1:Ni1:1 --direction 1 1 0 --only p1.scale p1.a pair1.center --out shell
.\kailong.cmd joint run --config shell/config.json --only p1.scale p1.a pair1.center pair1.width --out shell2
```

使用自己的输入时，`joint init --gr` 可配合 `--cif` 和 `--block` 指定结构块。先用 catalog 的实际位点标签选择。冒号分隔相 ID、两个位点、该位点对按距离升序的第几壳（从 1 起）。可重复给出 --pair，默认检索到 6 Å。首次选壳前关闭 P2 专项。续修已有规则用 --set、--only 或 --freeze-all，无需再次添加。--clear-pairs 清空壳层规则，短程有序由 order 单独控制。

`--patch` 可整体替换 pairs、order、axis 数组。取 catalog 返回的 order_options 中的 rule 组成 order。每个 pair 的 center、width 包含 value、min、max、free 和 link。空链接表示独立，同类字段的同名非空链接共享数值、上下限与释放状态，首项作为独立变量。exclude 为 true 时两者均须固定且链接为空。只排除有物理依据的互斥位置。重复命中同一壳会报错。

距离区间按每轮起始结构左闭右开匹配，优化时固定成员，续修前确认新几何仍在范围内。order 仅适用于同一固定满占混合子晶格第一近邻，默认 α = 0。--direction 是实空间 [uvw]，用于各相轴对称展宽，默认 [001]。层间失配和 P2 专项沿 c 轴。

结果中的 local_pairs.csv、angles.csv、short_range_order.csv 按所启用的选项生成。local_effect.csv 的平均结构对照固定其他参数，不能用来替代重新拟合基线。显式大胞与缺陷接口见 [box](box40.md) 和 [ASE](ase40.md)。
