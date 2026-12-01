# 严格模板协议输入校验修复与迁移

审计日期：2026-12-01。适用协议：`stapep_ff14sb_esmfold_1ns_v1`。

状态：下面两处缺口在 `0.3.0.dev0` 中已复现，现由 **`0.3.0.dev1` 修复**。修复增加输入身份和几何有效性检查，不改变 ff14SB 参数、ESMFold 初始化、MD 条件或代表帧选择方法。原始五例参数、图哈希和实验记录不重写。

## 修复内容及支持边界

- E/Z 参考索引必须是有效整数，四原子互异，邻居按双键端点顺序真实相连。当前仅接受图上可证明的中性 `CH=CH`：每端除双键对端外仅有一个重原子邻居，且以单键连接，因此该重取代基相对隐式氢的 E/Z 含义明确。多取代双键或非碳双键直接报不支持，不能通过自行重签哈希绕过；通用 CIP 判定尚未实现。
- 保留原 `chemical_graph_sha256`，新增独立、有版本的 `stereo_reference_sha256`，绑定图哈希、双键端点、按顺序排列的参考邻居、E/Z 标签及角度解释。schema 1 仅兼容原五例冻结的化学身份；其他输入须使用 schema 2 的显式绑定。单双键都执行这一清单契约。
- 重复原子、零长度中心键、共线投影或非有限坐标不会再返回一个可被分类为 Z 的角度。独立审查将未定义的几何记为失败，也不允许借 `skip-geometry` 绕过此项输入有效性检查。
- 自定义残基不能覆盖标准 Amber 残基、质子化变体、端帽及终端名称；直接或间接的别名伪装同样拒绝。标准 ff14SB 必须审查的位置由登记图决定，实际拓扑名称、完整原子集合及参数都要匹配，缺少库条目不会静默跳过。
- 新审查报告和模板 provenance 记录上述校验模块的源码哈希及立体参考身份。源文件改变后，旧运行的续跑指纹不会自动迁移；运行中的任务继续使用原固定版本目录。

## 新参数清单迁移

原五例输入无需修改。其他已独立审计的化学图和参数包，应在**新的清单副本**中将 `schema_version` 设为 `2`，并绑定参考身份。例如在审阅真实原子、连接及 E/Z 含义后：

```python
from staplefold.config import load_config
from staplefold.stereo_contract import stereo_reference_sha256

config = load_config("case.json")
manifest["schema_version"] = 2
manifest["stereo_reference_sha256"] = stereo_reference_sha256(
    config["chemistry"], config["peptide"]["crosslink"]
)
```

这里的 `manifest` 是已读取的新清单副本；计算哈希仅建立一致性绑定，不能代替参数审计或授权任意新化学。禁止批量重写已有任务的 manifest、输入图或原验证记录。

## 0.3.0.dev0 的原始问题复现

以下小节记录修复前的行为；其中“当前实现”指 `0.3.0.dev0`。在 `0.3.0.dev1` 中，相同异常输入应触发 `ValueError`。这些历史复现没有启动物理计算。

随仓库提供的五例已审计配置及其匹配参数包不触发这两个缺口。复用这些案例时应保留其原始化学图、参数和 manifest；新序列、新化学、修改后的 E/Z 元数据或参数 manifest 仍须独立审计。五例通过的范围及计算方法见 [模板协议](TEMPLATE_PROTOCOL.md) 和 [五例验证说明](../validation/strict_protocol_20261201/验证说明.md)。

## 1. E/Z 参考邻居没有得到完整校验和身份绑定

### 触发条件与代码位置

对双键案例修改 `chemistry.staple.stereo_neighbors`，但不改交联位置、端点、键级、`stereo` 标签以及 `atoms`、`bonds`、`residues`、`net_charge`。

- [chemistry.py](../src/staplefold/chemistry.py) 的 `graph_hash()` 仅计算上述四个图字段，不包含顶层 `staple`。
- [template_protocol.py](../src/staplefold/template_protocol.py) 的 `validate_manifest_semantics()` 比较 `staple` 的位置、端点、键级和 E/Z 标签，但没有验证或绑定 `stereo_neighbors`。
- [strict_validation.py](../src/staplefold/backends/strict_validation.py) 的 `audit()` 使用这两个邻居计算二面角。当前 `dihedral()` 没有拒绝重复原子或退化的二面角。

### 最小复现

以下代码在仓库根目录运行，只改内存中的对象，不写回案例，不启动物理后端：

```python
from pathlib import Path
import sys

root = Path.cwd()
sys.path.insert(0, str(root / "src"))
from staplefold.chemistry import graph_hash
from staplefold.config import load_config, normalize_config
from staplefold.template_protocol import load_strict_manifest

folder = root / "cases/strict_protocol/2LDA_cis_Z"
config = load_config(folder / "case.json")
before = graph_hash(config["chemistry"])
# 原参考邻居为 [27, 63]；下面错误地换成双键端点本身。
config["chemistry"]["staple"]["stereo_neighbors"] = [28, 64]
config = normalize_config(config, root)
load_strict_manifest(config, folder / "parameters")
print(graph_hash(config["chemistry"]) == before)  # 当前实现输出 True
```

当前实现没有拒绝该输入。后续得到的二面角原子序列为 `[i, i, j, j]`，两个投影向量均为零；实际 `dihedral()` 函数对这一退化示例返回 `0.0°`。现有 `abs(angle) > 90` 分类规则因而把它判为 Z。

这证明错误的参考邻居可以绕过当前输入门禁，并使该项 E/Z 分类失去判别能力。它不表示任意错误输入都能通过其余拓扑、参数或几何检查。本次复现没有运行一个新的完整物理计算。

### 原审查的修复建议（现已实施）

在启动重后端前检查两个邻居均为有效整数索引、四个二面角原子互异，且邻居按交联端点顺序分别真实相连。将参考邻居及其 E/Z 解释纳入有版本的化学身份或 manifest 绑定，核对参考取代基的含义，并在几何计算中拒绝零长度中心键、退化投影和非有限二面角。将来修改身份计算规则时，应明确迁移版本，不能静默重写既有参数审计或回归记录。

## 2. 自定义残基别名能够关闭部分标准 ff14SB 比较

### 触发条件与代码位置

在 `strict_manifest.additional_residues` 中加入标准 Amber 残基名，例如 `ALA`。

- [template_protocol.py](../src/staplefold/template_protocol.py) 检查别名格式、前缀歧义及部分端帽名称，但没有禁止 `ALA` 等标准残基名成为自定义别名。
- [strict_validation.py](../src/staplefold/backends/strict_validation.py) 将 `additional_residues` 的键组成 `custom` 集合；建立标准残基比较集合时，直接跳过 `r.name in custom` 的残基。

### 最小复现

以下代码同样只修改内存，不写回参数包：

```python
from pathlib import Path
import copy
import sys

root = Path.cwd()
sys.path.insert(0, str(root / "src"))
from staplefold.config import load_config
from staplefold.template_protocol import load_strict_manifest, validate_manifest_semantics

folder = root / "cases/strict_protocol/9GF9"
config = load_config(folder / "case.json")
manifest = load_strict_manifest(config, folder / "parameters")
changed = copy.deepcopy(manifest)
changed["additional_residues"]["ALA"] = list(manifest["additional_residues"]["NLC"])
validate_manifest_semantics(config, changed)  # 当前实现不报错
print([i for i, name in enumerate(manifest["amber_residue_names"], 1)
       if name == "ALA"])  # [5, 6, 7]
```

复制的资产路径已经包含在原 manifest 的文件哈希清单中，因此这不是“缺少文件哈希”这一检查能够发现的问题。按照当前名称过滤规则，9GF9 中第 5、6、7 位 ALA 将不再进入标准 ff14SB 残基比较集合。

这里已复现的是 **manifest 语义检查接受冲突别名**，并依据源码确认该别名会改变标准残基审计集合；没有实际替换这些残基的力场参数，也没有运行“错误参数通过完整物理审计”的实验。不能把此结果描述为已经证明任意 GAFF2 参数均可通过整个流程。

### 原审查的修复建议（现已实施）

禁止自定义别名与标准 Amber 残基、质子化状态和端帽名称冲突。标准残基是否必须核对 ff14SB，应依据登记化学身份及规范化映射判断，不能仅由用户提供的 `additional_residues` 名称决定；同时检查经 `residue_aliases` 间接重命名标准残基的情况。新增参数包仍须接受实际拓扑与参数审计。

## 当前五例为何不触发这些缺口

本次对五例原始配置执行了 `load_config()`、`load_strict_manifest()`、参数文件 SHA256 校验及固定上游源码 SHA256 校验，均通过。另行检查了双键参考邻居和标准别名碰撞：

| 案例 | 双键端点索引 | E/Z 参考邻居索引 | 自定义别名 | 本次输入检查 |
| --- | --- | --- | --- | --- |
| 2LDA_cis_Z | `[28, 64]` | `[27, 63]` | PS5 | 四原子互异、索引有效、邻接顺序正确；无标准别名碰撞 |
| 2MYL_cis_Z | `[61, 101]` | `[60, 100]` | PS5 | 四原子互异、索引有效、邻接顺序正确；无标准别名碰撞 |
| 9FL8 | `[25, 62]` | `[24, 61]` | NLE、PS5 | 四原子互异、索引有效、邻接顺序正确；无标准别名碰撞 |
| 9GF9 | 单键，不适用 | 不适用 | NLC、HRC | 无标准别名碰撞 |
| 9GFC | 单键，不适用 | 不适用 | NLC、HRC | 无标准别名碰撞 |

索引均为登记化学图中的零基原子索引，不是 PDB 原子序号。表中的检查只说明这五份原始输入不触发上述两项缺口，不意味着所有潜在输入问题均已排除。

原 `0.3.0.dev0` 只读复现前后，四个严格协议源码文件及五例目录内全部文件共 41 项的 SHA256 保持不变。该次复现没有执行 ESMFold、LEaP、OpenMM、MD 或 AF3。后续 `0.3.0.dev1` 修复的测试与已有结构复查另行记录，不能追溯改写原五例的计算版本或实验依据。
