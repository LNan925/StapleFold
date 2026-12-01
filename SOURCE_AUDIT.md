# StapleFold 一体化整合：源码定位与接口核查

核查日期：2026-11-23。通过本机现有 kubeconfig 实际访问 `prd` 集群、`advisor-ssjxchs` 命名空间；不是仅根据历史记录推断。

此文件记录首次定位源码时的状态。后续通用接口和统一入口已经在 `src/staplefold/` 实现，使用方法与最新验证结果分别见 `README.md` 和 `VALIDATION.md`；以下原始源码核查记录保留。

2026-12-01 命名迁移补注：下表的本地副本路径、Pod/PVC 名称和远程路径保持首次核查时的原文。当前仓库中对应目录已由 `upstream/StapledFold-v0.1.0` 改为 `upstream/StapleFold-v0.1.0`；现行路径及逐文件哈希映射见 [NAMING_MIGRATION.json](NAMING_MIGRATION.json)，使用方法见[迁移说明](docs/NAMING_MIGRATION.md)。此补注不表示重新执行了当时的集群核查，也不改变 `SOURCE_INVENTORY.json` 的历史含义。

## 已找到的代码

| 组件 | Pod / 容器 | 容器内路径 | 本地副本 |
| --- | --- | --- | --- |
| 改造 AF3 发布包 | stapledfold-stage / stage | /workspace/repo_v010 | upstream/StapledFold-v0.1.0 |
| StaPep Python 包 | stapep-binder1743-workspace / workspace | /workspace/LN_projects/stapep/source/stapep | upstream/stapep-0.3.0 |
| StaPep 序列模板构建作业 | stapep-binder1743-workspace / workspace | /dataset/complex6248_peptide_templates_20261106/worker_anygpu.py | audit/stapep_template_worker.py |
| 独立序列参考拓扑构建 | 同上 | /dataset/complex6248_peptide_templates_20261106/reference.py | audit/stapep_reference.py |
| 单链 AF3 输入打包 | stapledfold-stage / stage | /workspace/af3_complex_all_20261108/mono_builder.py | audit/mono_builder.py |
| 参考模板 mmCIF 构建 | 同上 | /workspace/af3_complex_all_20261108/prior_template_builder.py | audit/prior_template_builder.py |
| 复合物引导特征生成 | 同上 | /workspace/af3_complex_all_20261108/features_complex.py | audit/features_complex.py |
| 复合物输入组装 | 同上 | /workspace/af3_complex_all_20261108/prepare_case.py | audit/prepare_case.py |

发布包挂载 PVC `stapledfold-workspace`。StaPep 运行时挂载 PVC `ln-projects`，该访问 Pod 中为只读；`/dataset` 挂载 PVC `stapep-binder1743`。路径只在对应容器挂载环境中有效。

StaPep `.git/refs/heads/master` 实际读取得到 `dcbb648a017ab59028aa4b5a0af8e3093b166c71`；setup.py 声明 0.3.0。本地仅复制 Python 包目录，未复制 StaPep 的完整 Git 仓库、环境或模型权重。

## 当前代码实际如何衔接

1. StaPep 模板作业调用 `PrepareProt`，使用 ESMFold 初始化，构建并核查 Amber 拓扑，然后优化、运行 MD、筛选代表构象、输出模板。所检查的 `worker_anygpu.py` 固定 500000 步、2 fs，即 1 ns；不能称为仅局部最小化。
2. `mono_builder.py` 读取模板 PDB 及化学定义，生成 AF3 输入、userCCD、参考 mmCIF 和 reference.json。这个文件的名称不代表它执行 StaPep 建模。
3. `prepare_case.py` 拼入受体、MSA、其他链和连接信息，把该批次的肽链重命名为 B。
4. `features_complex.py` 用实际 AF3 特征索引建立原子映射，生成 guidance.npz；当前版本固定肽链 B、两种子。
5. 发布包的 `scripts/round2_guidance/features.py` 则固定首链 A、六种子、一个额外共价连接。两个特征脚本不能直接互换。
6. `deployment/run_installed_inference.sh` 配置现有 V9 引导并执行改造 AF3。化学连接记录和参考坐标引导仍是独立路径。

## 第一种整合的实施边界

目标是统一软件入口：序列和化学定义 → 内部 StaPep 模板生成 → 原子映射及 AF3 输入 → 引导预测 → 结果与来源记录。不需要联合训练或重写 Pairformer。

需要从现有批次脚本中提取通用接口：模板生成、化学/CCD 校验、输入组装、特征与引导生成、推理、输出检查。去除导入即读取 campaign_manifest.json 的行为，以及写死的目录、链 ID、种子和批次约束。保留明确的肽链身份和各阶段文件哈希。

StaPep 与 AF3 可以保留独立 Python 环境，由同一个入口按阶段调用；统一使用不要求把两套依赖安装到同一环境。若使用集群统一运行容器，需要同时挂载两个运行时所需的 PVC，不能把来自不同 Pod 的绝对路径直接拼接使用。

模板策略（保留现有 ESMFold + 1 ns MD，或另做快速构建模式）应作为明确配置。快速模式需要独立验证，不能以现有 MD 模板作业的验证记录代替。用于几何引导的局部原子选择与 AF3 常规模板是否包含完整肽链，也必须分别记录。

## 本次完成范围

已定位源码、读取主要接口、下载本地副本并比较五个关键文件的远程/本地 SHA-256，全部一致。详细清单见 SOURCE_INVENTORY.json。

本次未修改集群原代码、未提交计算作业、未恢复历史批次。统一入口尚未实现，也没有新的一体化推理验证结果。
