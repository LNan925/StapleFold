# 固定的 StaPep 模板生成协议

新模板默认且仅采用 `stapep_ff14sb_esmfold_1ns_v1`，后端名为 `stapep_notebook`。这是用户确认的五例流程固化后的协议。`staplefold run` 仍统一调度模板、AF3 输入、引导特征和预测；不需要先手工运行 StaPep 再拼接 AF3。

`0.3.0.dev1` 修补 E/Z 参考邻居和标准残基别名两处输入校验缺口，保持上述计算方法和五例原始证据不变。修复范围、manifest 迁移和当前支持的双键类型见[输入审查记录](STRICT_INPUT_AUDIT.md)。输入检查与已有结构复查不等于重新运行 GPU/MD 或 AF3 预测。

## 固定的计算方法

| 阶段 | 方法 |
| --- | --- |
| 化学与力场 | 完整登记原子图、键级、电荷、手性、E/Z 和端帽；标准残基 ff14SB，加与本例匹配的非标准残基/交联 prepin、frcmod |
| ESMFold 输入 | 所有非标准残基替换为 A；仅为骨架预测移除端帽；本地 ESMFold 在 CPU 运行 |
| 结构构建 | 调用原 `PrepareProt`，由 LEaP 恢复真实残基、端帽和显式交联；检查退出码及 `Errors = 0` |
| 最小化 | 原 `Simulation.minimize()`，无额外几何或促螺旋约束 |
| MD | 原 `Simulation.setup/run`；OBC2 隐式水，300 K，摩擦系数 1/ps，`LangevinIntegrator`；CUDA mixed；500000 × 2 fs = 1 ns；每 100 步保存，共 5000 帧 |
| 原上游默认项 | 不添加 HBonds 约束；不显式初始化热速度；积分器随机种子为 0 |
| 导出 | 原 `_save_mean_structure(start_frame=0)` 选取 Cα 最接近平均构象的**真实轨迹帧**；不导出笛卡尔平均结构，不做选帧后的二次最小化 |

`random_seed=0` 是 OpenMM 的自动种子语义，不保证跨运行逐坐标一致。本协议固定的是计算方法和核验条件，不是每次随机轨迹的数值结果。

螺旋比例是观测结果，不是选帧标准。ESMFold 骨架中存在的 α 螺旋可能在无额外约束的 MD 中部分转为其他构象。这里没有按螺旋程度挑帧，也不承诺所有肽都成为长 α 螺旋；1 ns 单轨迹不等于平衡态采样。

## 化学身份不能被替换

- 有 NH₂ 端帽的图，在构建和 MD 中使用原生 Amber `NHE`（N、HN1、HN2），不能换成多一个甲基的 `NME`。没有此端帽的输入不能被自动补成酰胺。
- ESMFold 只接收替代字母；真实非标准残基、电荷、组氨酸质子化状态、端帽和交联必须在构建阶段恢复，并与登记图逐项核对。
- 单键/双键与 E/Z 是输入化学身份。对已支持的交联，若普通最小化仅暴露 E/Z 错误，可从原 LEaP 构建坐标做一次侧链构型修正，再使用相同的普通最小化；主链 N/CA/C/O 与 α 位甲基不动，力场和 MD 条件不变。不会通过换异构体标签或增加 MD 约束使检查通过。
- 当前侧链构型修正只覆盖已经验证的 PS5–PS5 类型。未通过已实现检查的输入会报错，且没有退回整肽 GAFF2、RDKit 初态或旧模板后端的路径。新化学仍需补充独立审计，尤其不能绕过[已知输入检查边界](STRICT_INPUT_AUDIT.md)。

原 notebook 的已知编号、NH₂/NME、交联行及键级等接口问题由适配器显式处理。代表帧导出只使用一次原辅助函数的选择，避免第二次 `pytraj.rmsd` 原地修改坐标。因此本协议遵循经核验的实验方法并修正明确缺陷，不声称逐字照搬 notebook 的历史错误。

## 输入与运行

可从 [9GF9 严格协议示例](../cases/strict_protocol/9GF9/case.json) 开始。五例参数包与配置保存在 `cases/strict_protocol/`，各包只适用于其登记的化学图；不能直接用于任意新序列。

案例的 `template` 可以只写：

```json
{"source": "stapep"}
```

归一化后会补齐固定协议。显式写出旧 `legacy`/`molecular_graph` 后端、`sequence` 初始化、非空 `esmfold_parent_map`、其他 MD 步数/步长/平台/种子等冲突配置时，入口会报错，不能静默纠正后继续运行。

生成模板必须提供完整 `chemistry`。运行时的 `graph_parameters_dir` 指向包含 `strict_manifest.json` 的分残基参数包。manifest 绑定化学图与资源哈希；包内参数路径相对 manifest 所在目录，搬移整个包无需改写参数绝对路径。受信任的 StaPep 源文件版本也参与校验和运行指纹。

```bash
cp cases/strict_protocol/9GF9/runtime.example.json cases/strict_protocol/9GF9/runtime.local.json
# 填写本机 StaPep、AmberTools、ESMFold、分残基参数包等资源路径。
staplefold inspect --config cases/strict_protocol/9GF9/case.json
staplefold run --config cases/strict_protocol/9GF9/case.json \
  --runtime cases/strict_protocol/9GF9/runtime.local.json --output runs/strict_template --until template
```

复制 runtime 到其他目录后，其相对路径应按新文件的位置调整。保留 runtime 示例原位置、另存相邻的 `runtime.local.json` 也可以。

去掉 `--until template` 即继续统一流程的后续阶段。仅关闭 AF3 扩散局部引导使用 `guidance.enabled=false`，不改变本模板协议；AF3 的 seeds、samples、受体 MSA/templates 等仍由原配置控制。

## 输出与核验

每个模板 attempt 保留 ESMFold 输入及原始结构、LEaP 构建结构、最小化结构、MD 末帧、最终代表帧、轨迹、参数/源码哈希和核验报告。实际输出以该 attempt 的 provenance 和 receipt 为准。

生成成功前会执行重原子、成键、氢数、净电荷、标准残基 ff14SB 参数是否被覆盖、手性、交联构型、几何、实际 MD 步数和输出帧来源等检查。E/Z 原子身份会在输入阶段校验，退化二面角直接拒绝；标准 ff14SB 审查位置由登记化学图确定，不能通过自定义别名关闭。修复边界见 [STRICT_INPUT_AUDIT.md](STRICT_INPUT_AUDIT.md)。失败 attempt 保留，不会触发旧方法兜底。

面向 AF3 的 `template.pdb` 仅含重原子；NH₂ 的两个氢因此不在这个文件中，端基氮仍保留。完整含氢代表帧可在 `upstream_mean_representative.pdb` 检查。`NH2CAP` 的三字符 PDB 别名可能是 `Q00`，此名称变化不代表酰胺端基被删除。

## 旧配置迁移边界

旧 `examples/h4.json` 和 `cases/9GF9/` 保留历史输入及结果依据，不能据此认为原整肽参数路径仍是当前默认生成方法。迁移时需要完整化学图、匹配的分残基参数包及新协议配置，不能仅把旧 backend 字符串改名后继续使用整肽 GAFF2 参数。

`template.source="existing"` 是明确导入已存在、已说明来源的结构，仍可用于历史结果复核和输入接口验证。它不执行本协议，也不会被标成新生成的严格协议模板。

轻量配置/接口测试通过不等于新化学已经经过物理验证；新增残基参数和连接类型仍需独立核验。五例真实计算的通过范围也不能外推为任意订书化学或预测准确性都已验证。
