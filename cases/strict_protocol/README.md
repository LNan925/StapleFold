# 已验证模板协议的五个回归案例

本目录对应用户确认的五例模板方法：标准残基 ff14SB、分残基/交联参数、非标准残基替换为 A 的 ESMFold 初始化、恢复真实化学结构、普通最小化、1 ns 无额外约束 MD，以及上游辅助函数选择的真实代表帧。

发布审查发现的两个异常输入检查缺口尚未修复，见[输入审查记录](../../docs/STRICT_INPUT_AUDIT.md)。本目录五份已审计的正确配置和参数清单不受这两个缺口影响；自行修改或增加化学输入仍须独立核查，不能由这五例通过推定任意新输入都有充分保护。

每例 `case.json` 只设置 `template.source = stapep`，其余模板设置使用正式默认值。`parameters/strict_manifest.json` 绑定完整化学图、分残基参数哈希及上游源代码版本；路径可以随本目录移动，未改变已核验参数的数值。

```bash
staplefold inspect --config cases/strict_protocol/9GF9/case.json
# 将 runtime.example.json 中环境和模型路径改为本机路径后：
staplefold run --config cases/strict_protocol/9GF9/case.json \
  --runtime cases/strict_protocol/9GF9/runtime.local.json \
  --output runs/9gf9_protocol_v1 --until template
```

这些是模板回归案例，已去掉受体上下文以避免将模板验证误作复合物预测。正式复合物输入应保留自己的 AF3 context、MSA、种子及采样设置，只更新模板协议和对应的分残基参数包。

原始五例包含 C 端酰胺化。2LDA、9FL8、9GF9、9GFC 的 RCSB 序列/化学记录明确包含 NH2；2MYL 的坐标文件未列端帽，但原论文 [doi:10.1371/journal.pone.0121149](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0121149) 合成方法明确 N 端乙酰化、C 端酰胺化。代码按各自化学图保留端基，不会对其他无端帽肽统一添加 NH2。

更换序列或化学身份后，不能只修改哈希来复用本目录参数清单；必须重新构建和核验该案例的分残基拓扑。严格后端会检查完整图、氢数、净电荷、ff14SB 参数和实际构型，缺失参数时拒绝执行，不退回整肽 GAFF2。
