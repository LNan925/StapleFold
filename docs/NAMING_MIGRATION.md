# StapleFold 命名迁移

`0.2.0.dev2`（2026-12-01）将当前项目目录、启动器和新输出统一为正确名称 **StapleFold**。Python 包及统一命令仍为 `staplefold`。这次修改不增加 GPU/MD 实验，也不改变既有预测结果的科学结论。

`0.3.0.dev0` 保留本页命名接口，但新增了独立的[固定模板协议](TEMPLATE_PROTOCOL.md)。旧新生成配置需要完整化学图和分残基参数等协议迁移；仅按本页修改拼写不能把旧后端或整肽参数转换为新协议。历史已有模板导入仍有明确的独立含义。

## 目录和脚本

| 旧名称 | 新名称 |
| --- | --- |
| `upstream/StapledFold-v0.1.0/` | `upstream/StapleFold-v0.1.0/` |
| 该目录中的 `scripts/run_stapledfold_inference.sh` | `scripts/run_staplefold_inference.sh` |

仓库内现行安装说明、运行配置示例和打包引用使用新路径。旧目录和旧脚本没有保留为别名或包装入口，所以仓库外的调用者需要同步更新引用。例如，9GF9 的 `runtime.json` 应把 `af3_runner` 改为当前安装位置下的：

```text
upstream/StapleFold-v0.1.0/src/alphafold3/run_alphafold.py
```

配置中的相对路径仍相对配置文件解析；已有绝对路径需按实际安装位置修改。远程服务器上的旧部署不会因为 GitHub 改名而自动搬迁。为旧运行保留旧版本及原路径，升级后的新运行使用更新后的配置和新的输出目录。

## Python 环境变量

历史 AF3 启动器现在优先读取 `STAPLEFOLD_PYTHON`。仅在新变量未设置或为空时，才回退到 `STAPLEDFOLD_PYTHON`；两者都提供时，新名称优先。

```bash
export STAPLEFOLD_PYTHON=/absolute/af3-env/bin/python
```

此变量只用于这些历史启动器。统一命令 `staplefold run` 继续使用 `runtime.json` 中的 `af3_python`，无需额外设置上述环境变量。命名迁移不会安装或重建 AF3 环境。

## 新状态标记与旧报告

新生成的状态使用正确拼写：

| 历史标记 | 新标记 |
| --- | --- |
| `STAPLEDFOLD_OUTPUT_INTEGRITY_PASS` | `STAPLEFOLD_OUTPUT_INTEGRITY_PASS` |
| `STAPLEDFOLD_INSTALL_IMPORT_PASS` | `STAPLEFOLD_INSTALL_IMPORT_PASS` |
| `STAPLEDFOLD_EXAMPLE_GUIDANCE_PASS` | `STAPLEFOLD_EXAMPLE_GUIDANCE_PASS` |
| `STAPLEDFOLD_FULL_VALIDATION_PASS` | `STAPLEFOLD_FULL_VALIDATION_PASS` |
| `STAPLEDFOLD_RECOVERY_VALIDATION_PASS` | `STAPLEFOLD_RECOVERY_VALIDATION_PASS` |

新 `output_validation.json` 的 `status` 只写 `STAPLEFOLD_OUTPUT_INTEGRITY_PASS`。原始历史 JSON、日志和完成标记保留当时真实生成的文字，不重新写成新名称。统一入口的 `STAPLEFOLD_RUN_COMPLETE` 等既有正确状态保持不变。

仓库内统一预测流程依据验证函数成功返回、子进程退出码和输出文件执行后续步骤，没有对旧完整性状态字串做严格比较。若仓库外的统计或监控脚本按字串筛选，应让它同时识别历史和新名称；仅凭本仓库检查不能判断这些外部脚本的具体情况。

这些成功标记表示相应执行或完整性检查通过，不表示预测准确性、逐键几何、结合能力或活性已经验证。

## 续跑与历史证据

统一入口的 `--resume` 会校验配置、运行时路径、源码及已完成阶段产物的哈希。即使只修改状态文字，源码哈希也会变化；改变 `af3_runner` 路径同样改变运行契约。因此新版本不能直接接管旧版本的运行目录并绕过核查。

续跑旧任务时，应使用当时相同的代码版本、环境、路径、配置和未修改的产物；旧代码仍可通过 Git 历史或相应已发布标签获取。使用本版本开展新任务时，更新路径并选择新的输出目录。不要修改旧 `run_manifest.json`、receipt 或输出报告来强行通过校验。

`SOURCE_INVENTORY.json` 记录最初采集的路径和字节哈希，继续保持原样。`SOURCE_AUDIT.md` 的历史 Pod/PVC 名称、远程路径和本地副本位置也保留原文，并增加现行目录映射说明。历史资源清单中的旧 CCD URL 没有被替换为未经发布的新地址。

根目录的 [NAMING_MIGRATION.json](../NAMING_MIGRATION.json) 提供旧新路径及哈希对应；[RELEASE_MANIFEST.json](../RELEASE_MANIFEST.json) 描述本次发布的现行文件。历史 AF3 基础目录包含本次命名补丁，因此不能再将整个目录称为逐字节不变的冻结快照。保留的模型、化学参数和原始证据是否逐字节一致，以迁移核查记录为依据。

## 引用与安装

当前软件使用根目录 [CITATION.cff](../CITATION.cff) 引用，安装使用 [INSTALL.md](INSTALL.md)。嵌套 v0.1.0 引用文件保留其历史版本与日期，订正软件名并指向当前仓库的引用说明；本次不声称当前仓库存在新的 `v0.1.0` release，也未重新发布历史 CCD 资源。
