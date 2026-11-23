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

## 受体与模型输出

受体 context 应有 MSA/templates，或显式提供空值以选择 query-only 输入。9GF9 的 [context.json](../cases/9GF9/context.json) 含受体 A 的序列、MSA 和四对二硫键，没有实验结合构象坐标。

完整预测命令：

```bash
staplefold run --config case.json --runtime runtime.json --output runs/my_case
```

输出保留输入与资源哈希、各阶段日志、原子映射、引导特征、原始预测 CIF、置信度和完整性检查。`STAPLEFOLD_RUN_COMPLETE` 证明流程与输出检查完成，**不证明逐键几何全部合格**；9GF9 的具体限制见 [结果说明](../results/README.md)。
