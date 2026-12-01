# 0.3.0.dev1 输入校验修复证据

这是修复版对五例已保存结构的 CPU 复查，不是新的 GPU/MD 模拟。
`CPU_REVIEW_PASS.json` 记录五例 × 最小化、末帧、代表帧的 15 次审查；原拓扑、坐标及原审查值均保持不变。
报告比较使用落盘 JSON，并保留原定 1e-10 数值容差，避免 Python tuple 与 JSON list 的表示差异。

`reports/` 保存新审查结果；汇总中的绝对路径指向原始集群位置，报告文件在此目录按同名提供，可用记录中的 SHA256 核验。
`CANDIDATE_SOURCE_MANIFEST.json` 是实际部署目录的文件清单，不代表整个 GitHub 仓库。
`ACTIVATION.json` 记录独立新目录及入口切换。当前批次及其未来子任务继续固定各自的版本，原源码及续跑指纹未变。
`SYNC_REPORT.json` 核对 8 个修复源文件在本地、GitHub 发布副本和集群间的哈希；原有四处公开命名/兼容差异仍明确保留。

历史五例参数及实验记录位于 `../strict_protocol_20261201/`，本次没有改写。
新参数清单迁移及 E/Z 支持范围见 `../../docs/STRICT_INPUT_AUDIT.md`。
