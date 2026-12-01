# 输入 StapleFold

通常需要两个 JSON：`case.json` 描述预测对象与采样设置，`runtime.json` 描述服务器环境与资源路径。受体上下文和新化学类型可拆成单独文件，路径相对引用它们的配置文件解析。

本版本沿用已经核验的五例模板方法，并在 `0.3.0.dev1` 修补 E/Z 参考邻居及标准残基别名校验。新参数清单使用 schema 2，原五例 schema 1 清单按固定化学身份兼容，详见 [STRICT_INPUT_AUDIT.md](STRICT_INPUT_AUDIT.md)。自建化学图和参数清单仍须独立审计，不能把“可解析”当作完整物理验证。

## 案例输入

从 [严格协议 9GF9 示例](../cases/strict_protocol/9GF9/case.json)开始修改。新模板生成要求完整化学图及与该图匹配的分残基参数；旧 `examples/h4.json` 和 `cases/9GF9/` 留作历史记录，不能直接代表当前默认生成方式。主要输入是：

- `peptide.chain_id`：预测中的肽链 ID。
- `peptide.tokens`：逐残基数组，每个元素表示一个残基；推荐始终使用数组，避免混合字符串分隔的歧义。
- `peptide.crosslink.positions`、`atoms`、`bond_order`、`stereo`：连接的两个位置、原子名、键级及适用的 E/Z。
- `peptide.disulfides`：需要保留的原生二硫键位点。
- `template`：生成或显式导入。新生成时固定采用[模板协议](TEMPLATE_PROTOCOL.md)，不能通过覆盖初始化、MD 长度、随机种子或平台切回其他方法。
- `af3.seeds`、`num_samples`、`num_recycles`：例如 `[1,2,3,4,5,6]` 和 `5` 表示 30 个采样结构。
- `af3.context_input`：可选的 AF3 原生 JSON，包括受体、MSA、模板、其他链、配体和连接。

位置使用 **1-based** 编号。完整化学图模式下端帽也是独立编号位置：9GF9 的桥是含端帽的 B8 NLE CE–B11 HRG NH1，对应去掉端帽后肽段第 7、10 位。

## 非天然氨基酸与参数

连接的两个原子只能定义桥的端点，不能代替非天然残基的全部原子信息。

`chemistry` 必须包含完整原子图、键、形式电荷、立体化学和匹配 CCD。新生成使用标准残基 ff14SB 加非标准残基/交联的分残基参数；`runtime.graph_parameters_dir/strict_manifest.json` 必须匹配该完整输入，并记录参数及固定 StaPep 源码的哈希。相对参数路径按 manifest 所在目录解析。

当前示例见 [严格协议 9GF9 参数包](../cases/strict_protocol/9GF9/parameters/strict_manifest.json)。它只适用于所登记的序列、端帽和化学图。旧 [registered_chemistry.json](../cases/9GF9/registered_chemistry.json) 和 [整肽参数目录](../cases/9GF9/parameters_sp_planar/)保留历史结果的来源，不能作为新严格协议的参数包，也不能改 backend 名称后直接复用。

`0.2` 系列曾提供的生成后端、可变时间步和 ESMFold 母体字母覆盖不再是新生成模板的选项；新协议固定 500000 步、2 fs、CUDA mixed、ESMFold CPU 和全部非标准残基映射为 A。`template.source="existing"` 仍表示明确导入已有结构，不会被标记为新协议生成。

## 引导和原子映射

`guidance.enabled` 默认 `true`，只接受 JSON 布尔值。设为 `false` 仅关闭局部 V9 扩散引导；固定模板生成、常规 AF3 肽模板、CCD、MSA/上下文和额外共价连接仍按各自配置使用，特征构建和完整性检查仍执行。成对比较条件见[引导消融说明](guidance_ablation.md)，本次未执行新的 AF3 消融实验。

实际 AF3 特征若不含引导肽最后一个残基的 `OXT`，入口仅允许该末端原子缺失，从引导参考中省略它并记录 `unpredicted_terminal_atoms`。其他重原子不匹配仍报错；该兼容处理不修改原始模板文件。

## 受体与模型输出

受体 context 应有 MSA/templates，或显式提供空值以选择 query-only 输入。历史 9GF9 的 [context.json](../cases/9GF9/context.json) 含受体 A 的序列、MSA 和四对二硫键，没有实验结合构象坐标。五个 `cases/strict_protocol/` 输入均未设置受体 context，用于模板回归；构建复合物预测输入时须显式加入相应上下文。

完整预测命令：

```bash
staplefold run --config case.json --runtime runtime.json --output runs/my_case
```

输出保留输入与资源哈希、各阶段日志、原子映射、引导特征、原始预测 CIF、置信度和完整性检查。`STAPLEFOLD_RUN_COMPLETE` 证明流程与输出检查完成，**不证明逐键几何全部合格**；9GF9 的具体限制见 [结果说明](../results/README.md)。
