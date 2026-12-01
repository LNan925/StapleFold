# 9GF9 StapleFold 预测任务

**历史任务记录（0.2.0.dev0）。** 本目录保留 2026-11-23 的输入、整肽 GAFF2 参数及 AF3 结果依据，不属于当前默认模板协议。新模板请使用[严格协议 9GF9 示例](../strict_protocol/9GF9/case.json)及其分残基参数，见[固定模板协议](../../docs/TEMPLATE_PROTOCOL.md)。旧配置会被新生成入口拒绝，不能只改 backend 名称后沿用这些整肽参数。

GitHub 历史发布说明：本目录公开 `case.json`、`context.json`、完整化学注册、当时使用的 `parameters_sp_planar/`、ff14SB ARG 参数参照及选取的检查报告。其余下述任务脚本、初始失败参数、集群作业配置和运行目录属于本地/集群实验档案，不在 Git 发布清单中。历史 `runtime.example.json` 仅供追溯；当前运行方法见[服务器安装说明](../../docs/INSTALL.md)。

请求：种子 1–6，每个种子 5 个采样结构，共 30 个，10 次 recycle。

## 选取的复合物

- 实验来源：RCSB 9GF9，受体 A 链与其接触的 G 链肽。
- 受体：101 个氨基酸，预测编号 A1–A101；保留四对原生二硫键。
- 肽：15 个氨基酸，加 N 端 ACE 和 C 端 CONH2 两个端帽，共 17 个编号位置，预测链 B。
- 序列：Ac–KETAAA–NLE–FE–HRG–QHMDS–NH2。
- 桥：含端帽编号 B8 NLE CE–B11 HRG NH1，单键；不含端帽时为肽段第 7、10 位。
- 受体 MSA：精确序列查询，2917 条记录，搜索回执在 `msa_search/`。

## 预测方法与化学来源

本任务使用 StapleFold 统一入口。肽模板从序列经 ESMFold 初始化，然后使用已登记的完整 NLE/HRG/端帽原子图和 Amber 参数，通过 StaPep/OpenMM 做 MD 与模板 QC，随后进入改造 AF3 的 V9.3B 引导预测。受体使用序列和 MSA；不将 9GF9 的受体或肽结合构象坐标作为预测模板。

完整肽化学图包含 125 个重原子，补氢后为 243 个原子。保留 NLE 的直链侧链、HRG 的额外亚甲基、HRG 内部 CZ=NH1 双键及跨残基 CE–NH1 单键。登记的 HRG NH1 为 +1；物理参数采用 Lys +1、Asp/Glu −1、中性 His、胍基桥 +1 和中性端帽，总电荷 −1。

这是新接入的完整分子参数路径：**整条带帽肽采用 GAFF2，在 MMFF 预优化几何上计算 AM1-BCC 单点部分电荷**。胍基中心的通用面外项曾导致第一轮 MD 平面性检查失败；随后按 Amber ff14SB ARG 同类中心的实测参数定义，将该项从 1.1 改为 10.5 kcal/mol，并重新构建拓扑、核查和运行 MD。它是带有明确同类项转移的 GAFF2 参数路径，不是原烃桥流程的 ff14SB 分残基模型。

参数核查覆盖原子/连接一致性、键角和二面角参数完整性、净电荷、手性及指定端点的氢数。修正后的 1 ns MD/模板 QC 通过，QC 阈值未改。计算检查不等同于实验验证。

## 文件

- `case.json`：正式 6 种子、每种子 5 个样本的 StapleFold 配置。
- `registered_chemistry.json`：完整原子图和匹配的 CCD 定义。
- `context.json`：受体序列、MSA、四对二硫键。
- `source_facts.json`：来源链与预测链编号映射。
- `parameterize.py`、`audit_parameters.py`：参数构建和独立核查。
- `run_9gf9.py`、`gpu-job.json`：通过统一入口执行正式预测。
- `collect_results.py`：预测完成后收集 30 个原始结构及置信度；实验坐标仅在此时用于 RMSD 评估。

正式完成标记为集群任务目录中的 `COMPLETE.json`，其状态必须是 `9GF9_STAPLEFOLD_30_MODELS_PASS`。交付还需 `DELIVERY_COMPLETE.json` 与逐文件哈希核查。技术预检查的 `STAPLEFOLD_FEATURES_PASS` 不能替代正式预测完成。

## 实际结果与限制

正式结果在 `run_planar/`，通过 `run_9gf9_planar.py` 调用 StapleFold 统一入口；种子 1–6 各 5 个样本，共 30 个，10 次 recycle。预测完成时间为 2026-11-23 10:20:26 UTC。所有 30 个模型的输出完整性、两个链的重原子身份和桥键单键标注已核实。

**原始预测的局部化学几何没有全部通过。** 桥键 CE–NH1 为 1.472–1.474 Å；按 NLE/HRG 局部重原子键长相对模板力场平衡值偏差 >0.2 Å 的粗筛，10/30 个模型有明显异常，最大偏差 1.858 Å。最高置信度模型 seed6/sample3 的 HRG CA–CB 为 1.374 Å，仍较平衡值 1.535 Å 偏短 0.162 Å。不能把其余 20 个低于粗筛阈值的模型称为已完成全部化学 QC。

没有改动 AF3 原始坐标来修复或隐藏这些问题。最高置信度结构的 ipTM 为 0.92；以受体 101 个 CA 对齐实验 A 链后，肽 15 个 CA 相对实验 G 链的 RMSD 为 1.521 Å。这些分数和 RMSD 不替代逐键几何检查。

正式交付附件：GitHub [v0.2.0-dev0 release](https://github.com/LNan925/StapleFold/releases/tag/v0.2.0-dev0) 中的 `9GF9_StapleFold_30_models_with_QC.zip`；本地原件保留在 `../../results/`。逐结构值在包内 `summary.csv`，完整异常键在 `raw_chemistry_audit.json`。本地重新解包、核对 30 个种子/样本组合和 126 个文件哈希均通过，原始模型坐标没有改动。
