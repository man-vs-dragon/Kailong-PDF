# CIF 导入、ASE 超胞和三维缺陷

在 ASE 超胞与三维缺陷窗口打开当前组、结构文件或已保存的 JSON 方案。设置 a、b、c 扩胞倍数后生成预览。点选三维模型或表格即可填入原子行号，多行用逗号分隔。选择操作并点击“应用并预览”。“撤销”移除最后一步，“清空”回到初始超胞。更改扩胞倍数前请先清空操作，避免把原行号用在不同的晶体上。

小模型用扇区显示同位元素的占比，灰色代表未占据部分。红叉标出已移除行原来的位置。同一位置还有其他元素时，移除一行只改变该组分。大模型从 1,400 行起采用散点，超过 25,000 行时抽样显示。表格和 CIF 始终包含全部输出行。导出 P1 结构可独立使用，保存 JSON 方案可重放构建过程。

## 输入与物理含义

- CIF 支持三维周期晶胞、分数坐标和 Å 制笛卡尔坐标、常用点号标签、分数与括号标准不确定度。优先使用明确的对称操作，其次使用 Hermann–Mauguin 名称、可识别的 Hall 设置或 1–230 编号。仅有编号时采用 GSAS-II 常规设置，非标准原点或轴向请提供实际操作。缺少对称性信息时需补全，完整无对称结构可明确指定 P1。
- 文件包含多个结构时选择所需数据块。普通 CIF 导入保留不对称单元、标签、同位占位、单独的文献数据块和所选块内的元数据。需要改写标签或选块时，输出头记录原块名与源文本 SHA256。生成 ASE 模型会展开为独立的 P1 行，保留正占位率及可用的等效 Uiso，Biso 按 B/(8π²) 换算。零占位行不构成实际原子，不纳入扩胞。
- 缺少元素列时从可辨识的位点标签读取。D、T 保留同位素标签，中子计算分别使用对应的散射长度，电子计算沿用 H 的电子散射因子。未提供占位列时按 CIF 常用默认值 1 处理，显式问号、未知原子和同位总占位超限会报错。磁性或调制结构请先提供三维核结构。具体探针的散射数据在计算 PDF 时另行检查。
- 无晶胞的 XYZ 文件需要填三个周期盒长，单位 Å，按正交盒和三维周期边界处理。多帧文件请先选出一个构型。含周期晶格的扩展 XYZ、POSCAR 等由 ASE 读取。分数坐标折回周期盒内。引入的盒长、缺陷和抽样构型都是建模输入，需另行检查密度、近邻距离与实验一致性。
- “部分占位抽样”按每个位置的占位独立抽取一个组分或空位。抽样后实际组成可能改变。随机缺陷只从指定元素的满占行中无放回选取，使用相同输入、版本、操作顺序和种子可重放。保留平均占位时无需抽样。

## Python 与自动化

在程序根目录启动已配置 GSAS-II 的 Python。将环境变量 `KAILONG_ASE` 指向安装了 ASE 的解释器。主进程负责 CIF 解析与对称展开，独立 ASE 进程负责几何和缺陷操作。无需启动桌面窗口。

```python
from pathlib import Path
import json
import ase40
import cif40

source = Path("example/synthetic_Fe.cif")
print(cif40.blocks(source))
text = cif40.read(source, block=cif40.blocks(source)[0])
model = ase40.build({
    "cif": text, "source_name": source.name,
    "repeat": [2, 2, 2], "seed": 137,
    "operations": [
        {"kind": "vacancy", "ids": [1]},
        {"kind": "substitute", "ids": [2], "symbol": "Si"},
        {"kind": "displace", "ids": [2], "shift": [0.1, 0, 0]},
        {"kind": "interstitial", "symbol": "D", "frac": ["1/8", 0.2, 0.3]}
    ]
})
print(model["counts"], model["history"])
Path(model["name"]).write_text(model["cif"], encoding="utf-8")
Path("model.json").write_text(json.dumps(model["spec"], ensure_ascii=False, indent=2),
                             encoding="utf-8")
replay = ase40.build(json.loads(Path("model.json").read_text(encoding="utf-8")))
assert replay["cif"] == model["cif"]
```

上述 Fe 超胞得到 Fe₁₄SiD。`cif40.read(path, parent=None, block=None)` 在无窗口模式下只自动选取唯一的有效结构，多结构时显式给出块名。GUI 取消返回 `None`。已有文本可用 `cif40.normalize(text, block=None)`。

`ase40.build(spec, python=None)` 接受 `cif` 文本或 `path` 路径，二选一。多结构 CIF 可用 `block` 指定块。普通 XYZ 例如 `{"path":"glass.xyz","box":[25,25,30]}`。省略时扩胞为 1 × 1 × 1，随机种子为 0。单次构建上限为 200,000 行，常规小晶胞 PDF 计算另有规模限制。

| 操作 kind | 所需字段 | 含义 |
| --- | --- | --- |
| vacancy | ids | 移除指定原子行 |
| substitute | ids, symbol | 替换指定行的元素，沿用原占位 |
| displace | ids, shift | 笛卡尔位移三个分量，单位 Å |
| interstitial | frac, symbol | 按超胞分数坐标添加满占行 |
| plane | normal, at, shift | normal 为整数 [h,k,l]。平移满足 (hx + ky + lz) mod 1 ≥ at 的原子，0 < at < 1，shift 为 Å |
| random_vacancy | element, count | 随机移除满占行 |
| random_substitute | element, count, symbol | 随机替换满占行 |
| random_displace | element, count, sigma | 各笛卡尔分量独立抽取零均值高斯位移，sigma 为单轴标准差，单位 Å |
| realize | 无 | 独立抽样部分占位，输出显式构型 |

操作按列表顺序执行。扩胞后从 1 开始分配行号，删除后保留其他行号，新增行号递增。可先用空操作列表检查 `rows`，每行依次为行号、标签、元素、x、y、z、占位、等效 Uiso。`sites` 按空间位置计数，`counts` 给出导出晶胞内各元素的加权数量。`history` 记录每步实际影响的行号，抽样步骤记录被移除的行。`spec` 内嵌源 CIF 文本，其他格式通过原文件路径和 SHA256 核验。保存对应 XYZ 或 POSCAR 文件供后续重放。
