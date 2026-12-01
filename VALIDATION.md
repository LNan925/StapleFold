# 验证记录

## 0.3.0.dev1：输入校验修复

修复 E/Z 参考邻居和标准残基别名两处缺口。发布工作树的 103 项 CPU 主测试与 11 项部署工具测试通过；另有 3 项编译 AF3 解析器检查因未安装该后端而跳过。35 项新增测试覆盖非法及合法参考、schema 迁移、退化角、别名伪装和标准位点选择。修复前的异常输入已真实复现，修复后同一输入被拒绝。

wheel 安装、版本、五例配置与搬移参数包、已有模板组装/续跑检查通过；包内 43 个代码及资源文件和 6 个许可证文件逐字节匹配发布源码。结果与源码哈希见 [publication_checks_031.json](validation/publication_checks_031.json)。本地 `E:\StapleFold` 原有 37 项测试及新增 35 项测试也通过；只同步修复相关文件，原始参数和实验数据保留。

五例原来的 GPU/MD 实验记录仍属于 `0.3.0.dev0` 候选。本次对其已保存的最小化、MD 末帧和代表帧执行 CPU 独立审查，15/15 通过，原有检查值在 1e-10 比较容差内一致；30 份原始输入文件哈希未变。不把已有结果重新标为 dev1 的模拟实验，不修改固定模拟方法或历史来源哈希。新结构复查记录和部署核对保存在 [input_fix_031](validation/input_fix_031/)。运行中的批次继续使用各自原先固定的版本目录；本次修复版放入独立新目录，仅供新的独立调用使用。

## 0.3.0.dev0：固定模板协议及发布同步

本版本同步已经部署的 `stapep_ff14sb_esmfold_1ns_v1` 方法，并保留 GitHub 已发布的命名及运行兼容改进。它不是将整个旧本地工作树覆盖到 GitHub，也没有在本次同步中重新执行 GPU/MD 或 AF3 预测。

既往候选快照的 [FINAL_VERIFICATION.json](validation/strict_protocol_20261201/FINAL_VERIFICATION.json) 和 [LOCAL_VALIDATION.json](validation/strict_protocol_20261201/LOCAL_VALIDATION.json) 记录 37 项本地测试通过、独立 wheel 检查通过。[REGRESSION_PASS.json](validation/strict_protocol_20261201/REGRESSION_PASS.json) 记录 `2LDA_cis_Z`、`2MYL_cis_Z`、`9FL8`、`9GF9`、`9GFC` 五例模板流程和五份独立审查通过，明确 `AF3_run=false`。37 项是当时的测试记录，不是本次发布测试数量。

五份 `MD_EXECUTION.json` 均记录实际完成 500000 步、2 fs、1 ns、每 100 步保存、CUDA、seed=0、无额外约束及无 MD 后最小化。ESMFold 采用协议规定的 CPU 初始化。2MYL 的一次侧链构型修正及其原始失败诊断一并保留，不能将五例结论扩大为所有新序列、化学类型或 AF3 准确性均已验证。

原始 [CANDIDATE_SOURCE_MANIFEST.json](validation/strict_protocol_20261201/CANDIDATE_SOURCE_MANIFEST.json) 的 126 项与冻结本地候选逐项匹配，五份独立审查报告的哈希与回归摘要一致。[FILES_SHA256.json](validation/strict_protocol_20261201/FILES_SHA256.json) 的 137 项校验通过；该旧清单不包含自身以及四个后补说明/验证文件，全部公开文件另由本次发布清单覆盖。原始 142 个证据文件保留不变，包含当时的集群路径和 Windows 检查路径；这些路径说明来源，不是新安装必须存在的位置。

本次现场同步核对的 40 个文件与冻结本地版本一致；发布集成中的 8 个严格协议核心文件与现场部署逐字节相同。GitHub 集成同时保留先前的命名、原子映射及其他兼容改进，因此不能把整个发布树称为五例计算时完全相同的源码快照。对应范围、文件清单和哈希见 [repository_cluster_sync_030.json](validation/repository_cluster_sync_030.json)。

本次集成后的 CPU 测试、安装与打包检查另记录在 [publication_checks_030.json](validation/publication_checks_030.json)，实际通过数量与环境以该记录和对应 GitHub Actions 为准。完整后端在全新服务器上的安装及新版本 AF3 端到端运行仍未由此次发布检查证明。

本次独立 Python 3.11/NumPy 2.4.6 环境中，68 项主测试及 11 项部署工具测试通过；3 项编译 AF3 解析器检查因未安装该后端而跳过，未计入通过数。重新构建的 wheel 安装、五例配置检查、参数包搬移后的哈希校验、已有模板组装与续跑通过。wheel 中 40 个源码/资源文件和 6 个许可证文件与发布源逐字节一致。

发布审查发现的两个异常输入检查缺口尚未修复，详情见 [STRICT_INPUT_AUDIT.md](docs/STRICT_INPUT_AUDIT.md)。五例已审计的正确清单不受这两个缺口影响。本次保持已验证部署方法的核心实现，新化学图及自建参数清单须独立审计。

## 0.2.0.dev2：2026-12-01 命名迁移

独立 Python 3.11 环境中，54 项主测试及 11 项部署工具测试通过；另有 3 项编译 AF3 解析器测试因未安装该后端而跳过，未计入通过数。命名专项测试实际执行 Bash 启动器并以桩解释器验证变量选择与参数传递，没有调用模型。新 wheel 的安装、H4/9GF9 输入检查、已有模板组装及续跑通过，36 个包文件与 6 个许可证文件逐字节匹配源文件。

264 个迁移文件的路径与哈希已记录。独立保护核查确认 276 个源码、参数和历史证据文件字节未变；142 个 Python 模块通过去除名称拼写差异后的语法树一致性核查。

本次将现行目录、启动器、环境变量首选名称和新输出状态统一为 StapleFold。兼容范围见[命名迁移说明](docs/NAMING_MIGRATION.md)，旧新路径及文件哈希对应见 [NAMING_MIGRATION.json](NAMING_MIGRATION.json)。发布检查记录为 [publication_checks_dev2.json](validation/publication_checks_dev2.json)，实测数量、环境和结果以该记录及对应 GitHub Actions 为准。

本次没有新增 GPU 推理、ESMFold/OpenMM 模拟或预测准确性验证。以下各节保留其原版本的验证结论，历史日志中的旧状态拼写、Pod 名称和原始路径不作回写；它们不是本版本的现行命令或新运行结果。

## 0.2.0.dev1：2026-12-01 更新范围

本次更新面向运行兼容性、显式配置和轻量回归检查。新增测试覆盖末端 OXT 映射边界、引导开关、模板设置以及注册图几何策略；CI 使用 Python 3.11 和 3.12，并安装 NumPy 测试依赖。测试定义见 `tests/`，CI 定义见 `.github/workflows/ci.yml`；本版本的发布检查记录为 [publication_checks_dev1.json](validation/publication_checks_dev1.json)，实际测试数量、环境和执行结果以该记录及对应 GitHub Actions 记录为准。

独立 Python 3.11 环境（NumPy 2.4.6）中，45 项 CPU 单元测试全部通过；重新构建的 wheel 安装、H4/9GF9 配置检查、已有模板输入组装及校验后续跑均通过。wheel 内的 36 个包源码与资源文件逐字节匹配发布源码；上游快照及参数资产保持不变。测试使用合成几何和既有输入资源，没有运行新的模型预测。

本次没有新增 GPU 推理、ESMFold/OpenMM 长程模拟或预测准确性验证。下文 H4、9GF9 及旧安装记录均来自此前源码快照，不能作为更新后完整计算后端重新验证的证据。模型权重、兼容 CCD 和科学计算环境仍需外部配置，全新服务器上的完整后端安装仍未验证。

## 0.2.0.dev0 及此前源码快照的历史记录

以下记录日期为 2026-11-23，对应开发版本 `0.2.0.dev0` 及该节标明的历史源码快照。其中的“本次”指当时的验证，不指 `0.2.0.dev1` 或 `0.2.0.dev2` 更新。

发布清单说明：本文件保留历史测试及其原始路径，不把这些路径当作公开仓库中每项都存在的安装资源。完整集群目录与批处理临时产物未提交 Git；选取的 H4 报告、CPU 摘要、9GF9 化学检查及发布检查报告随源码提供。`dist/` 中早期构建的 wheel 先于 NLE/HRG 扩展，不作为本次发布附件；本次附件从当前源码重新构建。旧 GPU Job/Pod 可能已经自动清理，持久验证报告才是运行完成证据。

通用接口与统一入口已实现；本地、真实 StaPep CPU 流程及真实 AF3 特征生成已通过。2026-11-23 08:23:11 UTC（北京时间 16:23:11），一个 H4 案例完成 ESMFold + 1 ns MD + 改造 AF3 的单卡完整测试，输出完整性检查通过。

### 历史检查已通过

| 检查 | 实际结果 | 证据 |
| --- | --- | --- |
| 配置、链/种子传播、上下文保留、错误输入、失败标记、续跑防篡改 | 6 个 unittest 通过 | `validation/local_tests.log` |
| 安装命令 | wheel 构建，独立 Python 3.11 venv 离线安装，`staplefold --version` 与 `inspect` 正常 | `dist/staplefold-0.2.0.dev0-py3-none-any.whl` |
| 安装后的批处理 | 两个独立配置均完成输入组装；再次执行时复用已校验阶段 | `validation/local_batch/batch_status.json` 及各案例事件日志 |
| 与历史 V9.3B 引导一致性 | 12 个数值数组逐项 `numpy.array_equal`；字段集合一致，唯一允许改变的是版本标签 | `validation/cluster_results_r3/CPU_INTEGRATION_CHECKS.json` |
| 自定义链与种子 | 肽链 P、种子 `[7,19]`；真实 AF3 parser/featurisation 通过 | 同上 |
| 复合物链顺序 | 受体 R、锌离子 Z、肽链 PEP；种子 `[0,17,93]`；真实 AF3 特征和原子映射通过 | 同上 |
| 跨阶段续跑 | 上述两个新配置的模板导入、输入和特征阶段均按文件哈希复用 | 同上及对应 `events.jsonl` |
| 新 StaPep 模板到 AF3 特征 | H4，序列构建初始化，CPU，1000 步 × 2 fs（2 ps）、100 帧；拓扑、模板 QC、输入组装和真实 AF3 特征全部完成 | `validation/cluster_results_r3/CPU_TEMPLATE_CHECK.json` |
| 代码一致性 | H4 验证时的本地 Python/CCD/参数文件与 r3 集群快照逐文件哈希一致；后续 NLE/HRG 扩展属于另一个源码快照，见下文 | `validation/IMPLEMENTATION_REPORT.json` |
| 原 AF3 源码保留 | 三个关键 AF3 源文件哈希与定位时一致 | `SOURCE_INVENTORY.json` 中对应原始值及本次复核 |

两个导入模板示例来自历史部署参考片段。它们用于接口和原行为回归，不代表重新运行了 StaPep，也不代表新的生物学复合物验证。CPU 新模板测试使用序列初始化和短 MD，不替代默认 ESMFold + 1 ns MD 的验证。

首次特征检查误用了仅限 1 GiB 内存的文件访问 Pod，发生一次 OOM 重启。随后已确认该 Pod 自动恢复，将测试移到独立的 8 GiB CPU Pod，完成上述测试并回收该临时 Pod；持久证据和源码均已保留。

### 历史 GPU 测试的实际状态

独立 Volcano Job：`staplefold-unified-smoke-1123`，命名空间 `advisor-ssjxchs`。

配置请求 1 张 A800，模板部分为 ESMFold 初始化、500000 步（1 ns）MD；AF3 部分为种子 `[23]`、1 个样本、1 次 recycle。这是执行与输出完整性的冒烟测试，采样/recycle 设置不等于正式评估默认值。

该任务最初因 GPU 不足排队，随后在 g3 节点获配一张 A800 并完成。当时核验的 Volcano Job 为 Completed、Pod 为 Succeeded，`GPU_E2E_CHECK_PASS`、`STAPLEFOLD_RUN_COMPLETE` 和 `STAPLEDFOLD_OUTPUT_INTEGRITY_PASS` 三项结果均已核实。预测产物为 1 个采样结构，种子 23、1 次 recycle。参与计算的源码文件与当时本地版本哈希一致。

本地证据位于 `validation/gpu_results/`：`GPU_E2E_CHECK.json`、`run_status.json`、`output_validation.json`、`template_provenance.json` 和 `run_manifest.json`。

代码与持久结果位置（`stapledfold-stage` 容器中的挂载路径）：

```text
/workspace/staplefold_integration_20261123_r3/
    gpu_validation/GPU_E2E_CHECK.json     # 只有真正完成后才会产生
    gpu_validation/run/status.json
    gpu_validation/run/logs/
    gpu_validation/run/predict/attempt_001/output_validation.json
```

查看状态：

```powershell
kubectl -n advisor-ssjxchs get vcjob staplefold-unified-smoke-1123
kubectl -n advisor-ssjxchs get pods -l volcano.sh/job-name=staplefold-unified-smoke-1123
kubectl -n advisor-ssjxchs logs staplefold-unified-smoke-1123-inference-0 -c inference
```

任务自带单次执行和集群时限，没有无限重试。排队、Running 或退出码 0 本身不替代 `GPU_E2E_CHECK_PASS` 和输出验证报告。

### 历史验证未证明的范围

官方数据库搜索分支、所有支持化学类型的逐类回归、默认多种子/5 样本/10 recycle 设置，以及预测准确性、结合能力或活性，尚未由本次验证证明。已完成的完整 GPU 测试限于一个 H4 案例和上述冒烟采样设置。

详细机器可读摘要：`validation/IMPLEMENTATION_REPORT.json`。集群测试源码在独立目录中，未替换原发布包或旧批次控制器。

### 历史 9GF9 NLE–HRG 案例

详见 `cases/9GF9/README.md` 与 `results/9GF9_StapleFold_30_models_with_QC/`。该案例使用新增的完整化学图注册后端，在独立的 `code_v4` 源码快照中运行；30 个原始预测已完成并通过完整性、原子身份和桥键标注检查。输入模板从序列生成，没有使用 9GF9 的实验结合构象坐标。

原始模型逐键复查发现 10/30 个有明显 NLE/HRG 局部键长异常，不能把运行通过、桥键闭合或高置信度等同于化学几何全部合格。所有原始坐标保留，具体数值已随交付标注。最终交付包的 30 个样本组合和 126 个文件哈希在本地核验通过。
