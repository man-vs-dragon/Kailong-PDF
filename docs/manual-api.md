# 人工精修命令行与智能体接口

桌面、命令行和外部程序共用同一份 [JSON 参数表](manual.schema.json) 及同一计算入口。调用者可以控制每个独立参数的初值、固定状态、上下界、线性关联、附加晶相、拟合范围和留出区间。程序只需本地文件。使用前先按 [README](../README.md) 配置 GSAS-II 的 Windows Python 环境。

## 先运行一次可复现的分步精修

在含 `kailong.cmd` 的目录打开 PowerShell。每个输出目录都应是新目录。

```powershell
.\kailong.cmd manual init --demo ni --out output/ni-model
.\kailong.cmd manual validate --config output/ni-model/config.json --only p1.scale p1.a
.\kailong.cmd manual run --config output/ni-model/config.json --preview --out output/ni-preview
.\kailong.cmd manual run --config output/ni-model/config.json --only p1.scale p1.a --out output/ni-stage1
.\kailong.cmd manual run --config output/ni-stage1/config.json --only p1.scale p1.a p1.sigma qdamp --out output/ni-stage2
```

`validate` 只检查，不写回参数。预览和第一轮采用同一初始工程，分别输出。第二轮使用第一轮的计算值作为初值，保留第一轮历史。打开 `output/ni-stage2/project.klproj` 可在桌面检查两轮曲线、残差及参数。跨轮比较 Rw 时应保持观测谱、评价点及窗函数相同。

## 输入与输出协议

| 命令 | 输入 | 结果 |
| --- | --- | --- |
| `manual schema` | 无 | `schema` 字段提供 JSON Schema，可用于生成编辑器或检查字段格式。物理约束仍需 `validate` 检查。 |
| `manual inspect` | `--project sample.klproj` | `groups` 列出各组的编号、标题、探针、区间、数据标度、计算记录数和当前状态。 |
| `manual init` | `--demo ni`、`--demo p2`、`--demo mix`、`--project` 或 `--gr` 选一种，另给 `--out` | 生成独立工程及完整参数表。创建时可直接设定范围、初值和自由参数。 |
| `manual validate` | `--config` 及可选变更 | 解析对称性、关联和边界，核对数据、拟合及留出区间，返回 `values`、`free` 和实际点数，不执行优化。 |
| `manual run` | `--config`、`--out` 及可选变更 | 精修并保存新工程。`--preview` 按当前值计算，行为对应 F5。 |

- `--group` 从 1 开始。省略时采用工程中的活动组。`validate` 和 `run` 默认从配置文件旁读取 `project.klproj`。外部配置或桌面导出的配置请显式指定 `--project` 和目标 `--group`。配置保存各相 CIF，外部配置可以替换结构，需确认与目标谱匹配。
- `init --project` 保留工程内其他组和原计算历史。若已选择人工精修记录且没有待应用的设置修改，则以当前结果续修。已有编辑会被保留。来自普通精修的参数由程序转换为人工模式初值。
- `--gr` 接收双列 UTF-8 文本，第一列为 r（Å），第二列为已约化 G(r)。必须同时指定 `--cif`、`--probe`、`--qmin`、`--qmax`、`--rmin`、`--rmax`、`--window`。相对 G* 另加 `--relative`。探针可为 `xray`、`neutron`、`electron`。窗可为 `rectangle`、`cosine`、`lorch`。
- r 区间单位为 Å，Q 区间单位为 Å⁻¹。工程中有未加窗倒空间信号时，修改窗口可重新变换。仅有 G(r) 时，务必填写原始处理所用的 Q 区间和窗，改动只会改变模型匹配条件。

```powershell
.\kailong.cmd manual init --gr example/synthetic_Ni.gr --cif example/synthetic_Ni.cif --probe xray --qmin 0.75 --qmax 20 --rmin 1.5 --rmax 16 --window rectangle --out output/ni-text
.\kailong.cmd manual inspect --project output/ni-stage2/project.klproj
.\kailong.cmd manual init --project output/ni-stage2/project.klproj --group 1 --out output/ni-resume
```

## 编辑模型

先通过 `init` 获取完整模型，再读取 `config.json` 中的 `params`。参数名以实际生成值为准。不同 CIF 的位点顺序、标签和空间群可能不同。

| 标识示例 | 含义 |
| --- | --- |
| `qdamp` | 公共实空间阻尼，Å⁻¹ |
| `p1.scale`、`p1.sigma` | 第一相强度尺度及附加配对展宽（Å）。多相尺度系数不等于质量分数。 |
| `p1.a`、`p1.b`、`p1.c` | 晶胞长度，Å。晶系决定哪些轴能独立释放。 |
| `p1.alpha`、`p1.beta`、`p1.gamma` | 晶胞角，度 |
| `p1.O1.x`、`p1.O1.y`、`p1.O1.z` | O1 位点分数坐标 |
| `p1.Mn1.occ`、`p1.O1.uiso` | 位点占位率和各向同性位移参数 Uiso（Å²） |

参数对象中 `value` 是输入值，`min` 和 `max` 是上下界，`free` 表示是否独立参与精修。`lock` 非空表示晶体学固定或从属关系，不得强行改写。`tie` 非空表示该值由 `factor × source + offset` 给出，关联参数的 `free` 必须为 false。系统会重新计算从属值，并核对范围、循环关系及同一位点总占位。来源和目标的单位换算及物理合理性由操作者核对。

![桌面版占位互补设置与对应的系数、常数](manual-ties.png)

### 控制顺序

1. `--remove-phase p2` 移除附加相。保留首相 p1。若其他相仍依赖此相，需先在配置中解除关联。
2. `--add-phase second.cif` 从 CIF 添加晶相，可重复。新编号及自由参数可从 `phases` 和 `free` 查看。采用与当前组相同的探针。
3. `--patch edits.json` 合并局部修改，只接受 `params`、`loss`、`max_nfev`、`capacity` 和 `exclude`。每个条目可填写 `value`、`min`、`max`、`free`、`tie` 中的部分字段。
4. `--set p1.a=2.92` 可重复设置独立初值或固定值。`--only p1.a p1.c p1.scale` 精确释放指定参数，其余固定或维持关联。`--freeze-all` 固定全部独立参数。两种选择互斥。
5. 命令行 `--loss`、`--max-nfev`、`--capacity` 和留出参数覆盖文件中的同名设置。损失函数可为 `linear` 或 `soft_l1`，迭代评估上限为 5–500 的整数。ATG 的 `--capacity` 取 50–100，设为 100 使用全量导数。
6. `--exclude 4.4 5.5 --exclude 9.2 11.8` 替换留出段，单位 Å，包含端点。留出点不进入训练。`--include-all` 恢复全部选定区间。

### 位点占位与 Uiso

以下补丁按随附 P2 模型的标签编写，保存为 `edits.json`。实例限定 Mn 占位在 0.75–1.00，Mg 占位与之互补，氧位点的 Uiso 单独设定。`tie` 为对象时自动关闭目标项的独立精修。显式写 `"tie": null` 可解除用户定义的关联。

```json
{
  "params": {
    "p1.Mn1.occ": {"value": 0.78, "min": 0.75, "max": 1.0, "free": true},
    "p1.Mg1.occ": {"tie": {"source": "p1.Mn1.occ", "factor": -1.0, "offset": 1.0}},
    "p1.O1.uiso": {"value": 0.009, "min": 0.0, "max": 0.025, "free": true},
    "p1.sigma": {"value": 0.08, "free": false}
  },
  "loss": "linear",
  "max_nfev": 60,
  "capacity": 80,
  "exclude": [[4.4, 5.5]]
}
```

```powershell
.\kailong.cmd manual init --demo p2 --out output/p2-model
.\kailong.cmd manual validate --config output/p2-model/config.json --patch edits.json
.\kailong.cmd manual run --config output/p2-model/config.json --patch edits.json --set p1.scale=0.2 --preview --out output/p2-check
.\kailong.cmd manual run --config output/p2-check/config.json --only p1.scale p1.a p1.c p1.O1.z --out output/p2-cell
```

预览中的 0.2 来自随附 P2 模拟信号的生成尺度。实验数据应先检查归一化，并单独释放尺度。最后一条只释放尺度、两个独立晶胞长度和氧 z。若也要精修前述占位和位移参数，需将 `p1.Mn1.occ` 与 `p1.O1.uiso` 加到 `--only` 的清单中。依次核对参数触边、相关性和留出误差。有效配对宽度与各原子 Uiso 可能有强相关，建议先固定其中一类。相对 G* 不支持仅凭拟合数值确定绝对占位。

### 多相试算

先用已知两相的 Ni + Fe 模拟谱验证回收。两相晶格常数设定值为 3.55212 Å 和 2.87500 Å。运行后检查 `values` 中的 `p1.a`、`p2.a` 和分相曲线之和。

```powershell
.\kailong.cmd manual init --demo mix --out output/two-phases
.\kailong.cmd manual run --config output/two-phases/config.json --out output/recovery
```

下面演示给已有单相模型增加 CIF。

```powershell
.\kailong.cmd manual init --demo p2 --add-phase example/synthetic_Ni.cif --out output/mix
.\kailong.cmd manual run --config output/mix/config.json --set p2.scale=0.05 --only p1.scale p2.scale --out output/mix-scale
```

这组命令只演示第二相的添加和尺度约束。P2 模拟谱并未加入 Ni 杂相。拟合系数非零本身不能验证实际材料含有该相。

## 程序调用与返回值

在已配置 GSAS-II 的 Python 中，从源码根目录运行。调用者应按参数列表传参，避免自行拼接命令字符串。

```python
import json
import subprocess
import sys

def manual(*args):
    p = subprocess.run(
        [sys.executable, "-B", "-X", "utf8", "src/kailong_cli.py", "manual", *args],
        capture_output=True, encoding="utf-8",
    )
    if not p.stdout.strip():
        raise RuntimeError(p.stderr or "No response from the interpreter")
    result = json.loads(p.stdout)
    if p.returncode or not result["ok"]:
        raise RuntimeError(result["error"])
    return result

cfg = "output/ni-model/config.json"
checked = manual("validate", "--config", cfg, "--only", "p1.a", "p1.scale")
print(checked["free"], checked["training_points"])
fitted = manual("run", "--config", cfg, "--only", "p1.a", "p1.scale",
                "--out", "output/agent-ni")
print(fitted["values"]["p1.a"], fitted["rw_percent"], fitted["converged"])
```

进入 `manual` 命令后，除 `--help` 外，标准输出为单个 UTF-8 JSON 对象。成功时退出码为 0，`ok` 为 true。命令参数错误返回 2，其余执行错误返回 1，字段为 `ok=false`、`code`、`error`。代码包括 `arguments`、`file`、`dependency`、`invalid_input`、`calculation`。若启动器无法定位解释器，需先用 `--doctor` 修复环境，此时可能没有 JSON。

| 输出 | 用途 |
| --- | --- |
| `summary.json` | 与成功响应同内容。检查 `group`、`sample`、`probe`、`scope`、`ranges`、`free`、`values` 及 `phases`。 |
| `config.json` | 可供下一轮读取。精修后采用该轮输出值，保留边界和关联。 |
| `project.klproj` | 可在桌面重新打开的完整工程，包含原始输入、各组记录和设置。 |
| `fit/settings.json` | 本轮计算实际使用的初值、范围和约束。 |
| `fit/manual_profile.csv` | 本轮观测、总计算、残差及各相分量，用于复查。 |
| `fit/manual_parameters.csv`、`fit/manual_diagnostics.json` | 本轮参数和诊断。按需读取各相 `refined_p1.cif`、`refined_p2.cif`。 |

`ok=true` 表示命令执行完毕。对正式精修还要读取 `preview`、`converged`、`bounds`、`rank`、`condition` 和 `notes`。`rw_percent` 为全段等权 Rw（%），`rw_train` 与 `rw_holdout` 对应训练段与留出段（%），未设置留出时后者为空。应将未收敛、秩不足或参数触边作为复核项。不同相模型或不同训练区间下的残差下降不能单独证明结构更准确。
