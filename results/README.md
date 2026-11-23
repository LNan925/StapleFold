# 9GF9 原始预测与几何检查

本预发布版的结果附件为 [v0.2.0-dev0 release](https://github.com/LNan925/StapleFold/releases/tag/v0.2.0-dev0) 中的 `9GF9_StapleFold_30_models_with_QC.zip`。完整实验目录和重复压缩包不放入 Git 历史。

附件 SHA-256：`65d827a261c6b1ede47f5adf7e49eccf1732cbf1ff71a7ab8d1a91ba00b56e26`。

- 受体源链 A，肽源链 G → 预测链 B。
- 从序列经 ESMFold / StaPep 生成模板；没有把 9GF9 实验结合构象坐标输入预测。
- 种子 1–6，每种子 5 个样本，10 次 recycle，共 30 个原始预测。
- 参数为整条封端肽 GAFF2 / AM1-BCC 单点电荷，加 ff14SB ARG 同类胍基中心面外项；详见 [案例说明](../cases/9GF9/README.md)。
- 30 个模型均通过完整性、原子身份和桥键单键标注核查。
- **10/30 个模型的 NLE/HRG 局部重原子键长相对力场平衡值偏差 >0.2 Å，最大 1.858 Å。** 其余 20 个低于此粗筛阈值，也不能称为已通过全部化学 QC。
- 最高置信度结构 seed6/sample3 的 HRG CA–CB 为 1.374 Å，平衡值为 1.535 Å。桥键闭合或高置信度不能替代几何核查。
- 该模型 ipTM 0.92；以受体 101 个 CA 对齐实验 A 链后，肽 15 个 CA 相对实验 G 链 RMSD 为 1.521 Å。实验结构仅用于预测完成后的评估。

原始坐标没有修复或替换。逐结构值见 [9GF9_summary.csv](9GF9_summary.csv)，逐键粗筛见 [9GF9_RAW_CHEMISTRY_AUDIT.json](9GF9_RAW_CHEMISTRY_AUDIT.json)，归档核验见 [9GF9_FINAL_VERIFICATION.json](9GF9_FINAL_VERIFICATION.json)。附件中 126 个文件哈希已核对。

预测输出适用 [AlphaFold 3 输出使用条款](../upstream/StapledFold-v0.1.0/src/alphafold3/OUTPUT_TERMS_OF_USE.md)及相应模型参数条款。不得把这些结果描述为已完成广泛准确性、能量或活性验证。
