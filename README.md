# StapleFold

StaPep 模板构建与改造 AlphaFold 3 的统一入口，开发版本 `0.2.0.dev2`。

项目正式名称为 **StapleFold**，Python 包和命令为 `staplefold`；引用本项目请使用根目录的 [CITATION.cff](CITATION.cff)。`0.2.0.dev2` 将当前源码目录、启动器和新输出状态统一为这一拼写，原始历史证据保持原样。已有部署的路径、环境变量及续跑注意事项见[命名迁移说明](docs/NAMING_MIGRATION.md)。

**研究预发布版。** [服务器安装](docs/INSTALL.md) · [输入说明](docs/INPUTS.md) · [验证记录](VALIDATION.md) · [版本变化](CHANGELOG.md) · [许可与来源](THIRD_PARTY_NOTICES.md)

本仓库发布统一入口、改造 AF3 源码、输入示例和选取的验证证据。模型权重、完整 CCD 和受体搜索数据库需要另外配置；`pip install .` 只安装统一入口。历史版本的 9GF9 测试生成了 30 个原始模型，其中 10 个存在局部键长偏差 >0.2 Å，详见[结果与几何限制](results/README.md)。本次命名迁移沿用 `0.2.0.dev1` 的运行修复和配置选项，没有新增 GPU/MD 结果。

输入肽序列、订书连接定义和可选的复合物上下文后，依次执行：

```text
StaPep / ESMFold 初始化 → Amber 拓扑与几何核查 → MD 与模板筛选
    → AF3 输入组装 → 实际原子索引映射与 V9.3B 引导特征
    → 改造 AF3 推理 → 输出完整性检查
```

批次目录、模板路径、肽链 ID、种子列表、采样数和 recycle 数均来自配置。新代码位于 `src/staplefold/`；`upstream/` 和 `audit/` 保留已定位的原版快照及迁移依据，不作为新入口调用的批次控制器。

这是集成预测工作流，沿用已有 AF3 权重和推理期几何引导，不进行联合训练。

## 运行

入口需要 Python 3.11+。StaPep 和 AF3 保留各自已安装的环境，入口通过子进程调用它们。实际 AF3 推理需要 Linux、受支持的 NVIDIA GPU 和自行获得授权的 AF3 权重。

不安装软件包也可以直接运行：

```bash
python3 staplefold.py inspect --config examples/h4.json
python3 staplefold.py run \
  --config examples/h4.json \
  --runtime /absolute/path/runtime.json \
  --output /absolute/path/new_run
```

复制 `examples/runtime.example.json` 到自己的配置文件，填写两个 Python 可执行文件、AmberTools、ESMFold 模型、改造 AF3 的 `run_alphafold.py` 和权重目录。配置文件中的相对路径均相对该配置文件所在目录解析；路径通过进程参数传递，不拼成 shell 命令。

也可以安装统一命令，安装操作不合并或重新安装两套模型环境：

```bash
python3 -m pip install .
staplefold run --config examples/h4.json --runtime runtime.json --output runs/new_case
```

Windows 可使用 `py -3.11 staplefold.py` 做配置检查和已有模板的输入组装；完整模型计算在 Linux 环境执行。

## 配置与阶段

`examples/h4.json` 是从序列开始的完整配置。关键字段如下：

| 字段 | 作用 |
| --- | --- |
| `name` | 案例标识；没有批次号要求 |
| `peptide.chain_id` | 指定引导肽链，可为 `P`、`B`、`PEP` 等大写字母组合；不依赖它排在第几条链 |
| `peptide.tokens` | 标准单字母残基和 `R3/R5/R8/S3/S5/S8/ORA/ORB`；也接受对应三字母名称 |
| `peptide.crosslink` | 两个内部残基的 1-based 位点、端点原子、键级及 E/Z |
| `peptide.disulfides` | 原生二硫键位点；同时保留在 StaPep 拓扑和 AF3 连接记录中 |
| `template.source` | `stapep` 自动生成，或 `existing` 导入明确来源的 PDB |
| `template.initialization` | 默认 `esmfold`；`sequence` 使用序列构建初始化，仍运行 MD/QC |
| `template.steps` / `report_interval` | 默认 500000 步 / 100；默认 2 fs 步长，即 1 ns、5000 帧 |
| `template.timestep_fs` | 默认 2 fs；注册图后端可设有限数值 `(0,2]`，模拟时长为步数 × 时间步 |
| `template.esmfold_parent_map` | 注册图 ESMFold 初始化专用的 CCD → 标准单字母代理映射；不改变化学图或 AF3 残基身份 |
| `template.temporal_bond_policy` | 默认 `strict`；`thermal` 显式启用有限的轨迹键长波动容忍，详见[输入说明](docs/INPUTS.md) |
| `template.platform` | `CUDA`、`CPU` 或 `Reference`；默认 CUDA |
| `template.use_af3_template` | 默认 true，保留原流程的全长 AF3 常规模板；false 时只使用局部片段引导 |
| `af3.seeds` | 非空、无重复的 uint32 整数列表，例如 `[7,19]` 或 `[0,17,93]` |
| `af3.num_samples` / `num_recycles` | 默认每种子 5 个样本、10 次 recycle |
| `af3.buckets` | 严格递增的 padding bucket 列表；实际选用值由特征检查确定并传给推理 |
| `guidance` | 锚点重复权重、端点权重、引导窗口与步长；默认保留原 V9.3B 设置 |
| `guidance.enabled` | 默认 true；false 仅关闭局部 V9 引导，常规模板和化学输入仍保留，见[消融说明](docs/guidance_ablation.md) |

当前明确支持一条被引导的肽链、一个订书桥和可选的原生二硫键。烃桥使用支持的 PR/PS 残基、C2–C2 双键及显式 E/Z；当前单键类型为 ORA C9–ORB C2。肽链不包含 ACE/NME 端帽，交联位点必须位于内部。未实现的化学定义会直接报错，不会自动替换为其他类型。

以上是默认的原有模板路径。当前源码另有显式 `chemistry` 注册模式，用完整肽原子图、匹配 CCD 和经审计的外部 Amber 参数支持新的化学类型及端帽；`template.backend` 为 `molecular_graph`，参数由 `runtime.graph_parameters_dir` 指定。首个案例是 [9GF9 的 NLE–HRG 及 ACE/CONH2 端帽](cases/9GF9/README.md)。该案例在历史源码快照上已完成 30 个原始预测，但 10/30 存在明显局部键长异常，不能据此宣称该化学类型已普遍验证或模型几何全部合格。仅输入 NLE/HRG 名称、没有完整注册数据时，入口仍会拒绝。

可以逐段执行：

```bash
# 仅模板生成
staplefold run --config case.json --runtime runtime.json --output run1 --until template

# 从已完成的模板继续到 AF3 输入组装
staplefold run --config case.json --runtime runtime.json --output run1 --until prepare --resume

# 继续生成引导特征；此阶段使用 CPU
staplefold run --config case.json --runtime runtime.json --output run1 --until features --resume

# 继续预测及检查输出
staplefold run --config case.json --runtime runtime.json --output run1 --resume
```

`--resume` 要求配置、运行时路径、源码及已完成阶段文件哈希一致。失败阶段保留旧 attempt 并建立新 attempt；它不恢复失败阶段内部的长 MD/AF3 计算。正常完成的阶段不会重复运行。若进程被强制杀死，可能留下 `.run.lock`；应核实没有运行进程后再清除自己的过期锁。

## 复合物和已有模板

`af3.context_input` 接受 AF3 原生 JSON 的文件路径或内联对象，保留其中的受体、其他链、配体和连接定义。受体可以出现在肽链前面。若其中已有同名肽链，序列和修饰必须与本次请求一致；该肽链模板由本次 StaPep 结果重新生成。

上下文中的 `userCCDPath`、`mmcifPath`、`unpairedMsaPath` 和 `pairedMsaPath` 会在移动输入前按原文件位置读入，不依赖旧目录。冲突的 CCD 定义会报错。上下文不得另行定义被引导肽链的 `extraCovalentAtomPairs`；其订书化学由 `peptide.crosslink` 统一产生。

默认要求受体已有已处理的 MSA/templates，或者明确填写空值以选择 query-only 输入，不会悄悄关闭受体搜索。需要自动运行官方数据流程时，在 runtime 中设置：

```json
{
  "data_pipeline": {
    "enabled": true,
    "arguments": {"db_dir": "/absolute/path/to/af3_databases"}
  }
}
```

其他所需 AF3 数据库/搜索程序路径可按 AF3 原生 flag 填入 `arguments`，通过参数列表传递。这个可选数据库搜索分支与具体数据库部署有关，尚未纳入本次回归验证。

`examples/existing_template_demo.json` 和 `examples/complex_demo.json` 使用历史部署参考片段做接口验证，不是新的 StaPep 生成结果。第二个示例含受体链 R、锌离子链 Z、引导肽链 PEP。无模型环境时可直接验证输入组装：

```bash
python3 staplefold.py run --config examples/existing_template_demo.json --output runs/import_demo --until prepare
```

## 任意批次

批次清单只包含案例配置文件路径，没有固定规模或批次编号：

```json
{"cases": ["case1.json", "case2.json"]}
```

```bash
staplefold batch --manifest examples/batch.json --runtime runtime.json --output runs/my_batch
```

案例顺序执行，默认遇错停止；`--keep-going` 会记录失败并处理其余案例。`--resume` 复用逐案已验证的阶段。每个案例的 `name` 必须唯一。统一入口不在后台无限重试，也不自行申请集群 GPU；请把命令放在已分配资源的作业内执行。

## 环境与结果

公共环境变量放在 runtime 的 `environment`；分别作用于 StaPep/AF3 的变量可放入 `stapep_environment`、`af3_environment`，例如不同的动态库路径。已有的、经过验证的 OpenMM 覆盖安装可通过 `stapep_module_paths` 显式指定，不需要更改原环境。环境配置、源码及输入哈希写入运行记录。

每个运行目录包含 `run_manifest.json`、`events.jsonl`、`status.json`、各阶段 `receipt.json`、日志和独立 attempt 目录。特征阶段保存实际原子映射、引导 NPZ 及所选 bucket；预测阶段保存推理调用参数和 `output_validation.json`。当 AF3 特征不含引导肽最后一个残基的 `OXT` 时，仅从引导参考中省略该原子并记录 `unpredicted_terminal_atoms`；其他重原子不匹配仍报错。

输入检查或模板 QC 失败不会写入成功 receipt。`STAPLEFOLD_RUN_COMPLETE` 表示预测和输出完整性检查完成；不代表预测准确性、结合能力或活性已经验证。

具体实测结果见 [VALIDATION.md](VALIDATION.md)。源码定位时的历史快照记录见 [SOURCE_AUDIT.md](SOURCE_AUDIT.md)。
