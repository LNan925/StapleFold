# 输入 StapleFold

通常需要两个 JSON：`case.json` 描述预测对象与采样设置，`runtime.json` 描述服务器环境与资源路径。受体上下文和新化学类型可拆成单独文件，路径相对引用它们的配置文件解析。

## 案例输入

从 [examples/h4.json](../examples/h4.json) 开始修改，或使用完整的 [9GF9/case.json](../cases/9GF9/case.json)。主要输入是：

- `peptide.chain_id`：预测中的肽链 ID。
- `peptide.tokens`：逐残基数组，每个元素表示一个残基；推荐始终使用数组，避免混合字符串分隔的歧义。
- `peptide.crosslink.positions`、`atoms`、`bond_order`、`stereo`：连接的两个位置、原子名、键级及适用的 E/Z。
- `peptide.disulfides`：需要保留的原生二硫键位点。
- `template`：模板生成方式、初始化、MD 长度、随机种子及计算平台。
- `af3.seeds`、`num_samples`、`num_recycles`：例如 `[1,2,3,4,5,6]` 和 `5` 表示 30 个采样结构。
- `af3.context_input`：可选的 AF3 原生 JSON，包括受体、MSA、模板、其他链、配体和连接。

位置使用 **1-based** 编号。完整化学图模式下端帽也是独立编号位置：9GF9 的桥是含端帽的 B8 NLE CE–B11 HRG NH1，对应去掉端帽后肽段第 7、10 位。

## 非天然氨基酸与参数

连接的两个原子只能定义桥的端点，不能代替非天然残基的全部原子信息。

默认路径使用内置支持残基及参数；新化学类型需要 `chemistry` 引用完整注册文件，其中包括完整原子图、键、形式电荷、立体化学和匹配 CCD，并配有已审计的 Amber 参数。`runtime.graph_parameters_dir` 必须匹配该完整输入。

9GF9 示例见 [registered_chemistry.json](../cases/9GF9/registered_chemistry.json) 和 [参数目录](../cases/9GF9/parameters_sp_planar/)。它使用整条封端肽的 GAFF2 / AM1-BCC 单点电荷，加 ff14SB ARG 同类胍基中心面外项。不能把这套参数直接用于任意含 NLE/HRG 的新序列。

注册图的双键桥应在 `chemistry.bonds` 中 `kind="staple"` 的权威键记录上提供 `stereo`（`E` 或 `Z`）和 `stereo_neighbors: [n1, n2]`。两个邻原子必须依次与该键 `atoms` 中的两个端点相邻，四个原子互不相同、索引有效，且 `stereo` 与 `peptide.crosslink.stereo` 一致。注册者须核实所选邻居对应各端的 CIP 高优先级取代基；代码检查连接关系与登记构型的一致性，不会自动重新计算 CIP 优先级。这些字段随键记录进入参数审计的图哈希；未进入审计的顶层 `chemistry.staple` 不受支持。单键桥无需双键立体化学字段。该输入校验不代表新的双键化学类型已经完成预测验证。

几何碰撞检查已包含 F、P、Cl、Br、I 的范德华半径；这只扩展相应检查的元素表，不能代替这些元素所在分子的完整 CCD、拓扑、力场参数和独立审计。

## 模板初始化与模拟时间

`template.initialization` 默认为 `esmfold`；`sequence` 使用已注册的序列构建坐标。注册图的标准氨基酸父序列只用于 ESMFold 初始化，并不替代完整化学图。

注册图 ESMFold 初始化可显式设置代理映射，例如：

```json
{
  "template": {
    "source": "stapep",
    "backend": "molecular_graph",
    "initialization": "esmfold",
    "esmfold_parent_map": {"HRG": "A"}
  }
}
```

这是合并到完整案例配置中的片段，不是独立案例。非空映射仅允许上述 `stapep + molecular_graph + esmfold` 组合；键必须是当前注册图已有的非端帽 CCD，值必须是一个标准氨基酸单字母。它覆盖注册文件中相应 CCD 的父字母，但保留注册原子、键、端帽以及 AF3 残基身份。`HRG → A` 仅展示设置语法，不代表该代理经过效果验证；用户应依据自己的初始化需求选择。实际父序列和代理映射记录在模板的 `initialization.json` 中。

`template.timestep_fs` 默认 `2.0`，必须是 `(0,2]` 内的有限数值，布尔值无效。非默认时间步只允许用于 `molecular_graph` 后端。模拟时长为：

```text
模拟时长 (ns) = template.steps × template.timestep_fs / 1,000,000
```

默认 `500000 × 2 fs = 1 ns`；改为 `1 fs` 而不改变步数时，时长变为 `0.5 ns`。`report_interval` 按步数计数，所以时间步改变也会改变保存帧之间的物理时间。步数必须能被保存间隔整除，且至少保存 100 帧。

## 模板几何检查

`template.temporal_bond_policy` 默认为 `strict`，也可显式设为 `thermal`。两种设置都作用于生成模板的轨迹检查，并保留最终最小化模板的重原子键长偏差上限 `0.1 Å`。

| 设置 | 轨迹重原子键长判据 |
| --- | --- |
| `strict` | 任一保存帧的任一重原子键相对参数平衡键长偏差 `>0.2 Å` 即拒绝 |
| `thermal` | `>0.2 Å` 计入时间窗告警；全轨迹或预热后窗口中，合并告警比例 `>1%` 或连续告警 `>5` 个保存帧即拒绝；任一偏差 `>0.3 Å` 仍直接拒绝 |

`thermal` 会改变部分轨迹的接收结果，并不是默认修复。时间窗中的告警还包括既有碰撞和局部平面几何告警；采用的是保存帧，结果会依赖 `report_interval` 和时间步。改变策略时应记录配置，并对比较组使用一致的判据。该选项不放宽手性、双键 E/Z 和最终最小化模板等其他检查。

注册图后端依据真实 C–N 连接及 N 的取代情况区分二级与三级骨架酰胺。二级酰胺按 trans 检查：深 cis（`|omega|<45°`）、cis 告警比例 `>1%` 或连续 `>5` 个保存帧均触发拒绝，最终模板距 trans 的偏差须 `≤45°`。三级酰胺（例如 X–Pro）允许 cis 或 trans，但最终模板距最近的 cis/trans 平面须 `≤45°`。允许 cis 只说明化学几何策略，不能推断该残基的实验结合构象。此分类检查属于注册图后端。

## 引导开关与 AF3 原子映射

`guidance.enabled` 默认为 `true`，只接受 JSON 布尔值。设为 `false` 时关闭局部 V9 引导；StaPep 模板构建、常规 AF3 肽模板、CCD、MSA/上下文和额外共价连接仍按配置使用，特征构建与完整性核查也继续执行。开关值写入运行摘要，成对比较的控制条件见[引导消融说明](guidance_ablation.md)。

实际 AF3 特征可能不包含引导肽最后一个残基的 `OXT`。入口仅允许这一个末端重原子在映射时缺失，将它从引导参考中省略并记录 `unpredicted_terminal_atoms`。其他位置的 `OXT`、其他重原子缺失或多出的重原子仍会报错；连接端点必须存在。该兼容处理不改动原始模板文件。

## 受体与模型输出

受体 context 应有 MSA/templates，或显式提供空值以选择 query-only 输入。9GF9 的 [context.json](../cases/9GF9/context.json) 含受体 A 的序列、MSA 和四对二硫键，没有实验结合构象坐标。

完整预测命令：

```bash
staplefold run --config case.json --runtime runtime.json --output runs/my_case
```

输出保留输入与资源哈希、各阶段日志、原子映射、引导特征、原始预测 CIF、置信度和完整性检查。`STAPLEFOLD_RUN_COMPLETE` 证明流程与输出检查完成，**不证明逐键几何全部合格**；9GF9 的具体限制见 [结果说明](../results/README.md)。
