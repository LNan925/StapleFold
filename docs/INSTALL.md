# 在 Linux 服务器部署 StapleFold

这是 `0.3.0.dev0` 研究预发布版，默认采用固定[模板协议](TEMPLATE_PROTOCOL.md)。`0.2` 系列中的旧模板后端保留为历史实现。已有部署须同时核对[名称与路径迁移](NAMING_MIGRATION.md)和新协议输入要求；已发布旧版本不会自动获得本次更改。完整后端尚未在一台全新、无预装依赖的服务器上完成安装验证。新化学输入还须注意[尚未修复的输入检查缺口](STRICT_INPUT_AUDIT.md)，不能仅靠配置检查推定化学身份已充分审计。

## 1. 下载并安装统一入口

```bash
git clone https://github.com/LNan925/StapleFold.git
cd StapleFold
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install ".[test]"
staplefold --version
staplefold inspect --config cases/strict_protocol/9GF9/case.json
python -m unittest discover -s tests -v
```

入口使用 Python 3.11+，配置与调度部分使用标准库。`.[test]` 另外安装 CPU 回归测试所需的 NumPy；仅安装入口可使用 `pip install .`。上述操作不会安装 StaPep、AF3、CUDA 或模型权重，也没有运行预测。

可以先做不需要模型环境的输入组装检查：

```bash
staplefold run --config examples/existing_template_demo.json \
  --output runs/prepare_demo --until prepare
```

该示例导入历史参考片段，只检查接口，不属于从序列生成模板的预测。

## 2. 准备 StaPep 后端

StaPep 和 AF3 使用不同环境，统一入口通过各自的 Python 调用它们。

- StaPep 上游：[dahuilangda/stapep_package](https://github.com/dahuilangda/stapep_package)。当前协议固定使用本仓库 `upstream/stapep-notebook-20261201/stapep/` 中的源码；已记录的来源 URL 和文件哈希见其 `SOURCE_MANIFEST.json`，分发范围见[该目录说明](../upstream/stapep-notebook-20261201/README.md)。该新快照未记录一个可据此确认的固定 Git commit；不要将旧 `stapep-0.3.0` 的来源提交套用到它。
- 按上游安装说明准备 AmberTools、OpenMM、ParmEd、NumPy、SciPy、pandas、RDKit、pytraj、Biopython、NetworkX、matplotlib、requests、PyTorch 和 transformers。不要把这些包装进 AF3 的 JAX 环境。
- 五例既往模板回归使用 Python 3.10 的 StaPep 环境，另有匹配驱动的 OpenMM CUDA 覆盖环境。当前仓库没有把这个环境封装成已验证的通用安装器。
- ESMFold 初始化使用本地 Hugging Face/transformers 格式的模型目录，配置为 `esmfold_model`。模型须按其发布方许可单独获取。
- `amberhome` 指向含 `bin/tleap` 的 AmberTools 根目录。
- 使用与完整化学图匹配的分残基参数包，例如 `cases/strict_protocol/9GF9/parameters/`。换序列、端帽或拓扑时，必须重新构建和审计匹配的包；旧 `parameters_sp_planar/` 整肽参数不能满足当前协议。

通过 runtime 的 `stapep_module_paths` 显式使用固定源码，不需要覆盖全局 StaPep 安装。例如在已准备好的环境中检查导入：

```bash
PYTHONPATH=/path/to/StapleFold/upstream/stapep-notebook-20261201 \
  /absolute/stapep-env/bin/python -c \
  'from stapep.molecular_dynamics import Simulation; import openmm, parmed, pytraj, torch, transformers'
```

源码目录不是完整 Conda 环境，上述科学计算依赖仍须另行准备。单独安装入口 wheel 不会安装模型环境，也不会下载模型权重或搬移这些外部资源。模板启动前会检查固定源码哈希，不能以不匹配的已安装版本静默替代。

## 3. 准备改造 AF3 后端与资源

必须使用本仓库的改造 AF3，官方未修改的 AF3 不包含本工作流需要的引导接口。

源码和原安装器位于：

```text
upstream/StapleFold-v0.1.0/src/alphafold3/
upstream/StapleFold-v0.1.0/deployment/install_linux.sh
```

原安装器接受一个**不存在的新环境目录**和一个**匹配的 CCD 归档**：

```bash
bash upstream/StapleFold-v0.1.0/deployment/install_linux.sh \
  /absolute/new-af3-env /absolute/resources/compatible-ccd.tar.xz
```

它安装 Python 3.11.13、JAX 0.4.34/CUDA 12 依赖，编译 C++ 扩展并恢复 CCD。执行前需有 Conda、Linux x86_64 和兼容的 NVIDIA 驱动；编译及解析依赖需要网络。

**CCD 资源尚未随本预发布版分发。** 历史 `download_ccd.sh` 及其清单指向旧仓库的历史 release，2026-11-23 发布检查时该旧仓库 API 返回 404。本次保留资源清单原始 URL，没有改成未经发布的新资源地址。安装器要求匹配的 CCD 归档；其原始归档 SHA-256 为 `7cefb8bce7adfcb16fc6b2b35cf366fa2c912b2e6cb25ca7b1bb32b2df1c477b`。来源文件和预期哈希见历史基础目录中的 `deployment/runtime_resources.json`、`ccd_download_manifest.json`。没有该资源时，可以先验证入口和输入组装；还不能按上述安装器完成实际 AF3 部署。

AF3 模型权重须通过 [Google DeepMind 的官方申请流程](https://github.com/google-deepmind/alphafold3#obtaining-model-parameters)获得，按其条款使用，不能从本仓库下载。`model_dir` 指向使用者自己的授权权重目录。

## 4. 配置本机路径

```bash
cp cases/strict_protocol/9GF9/runtime.example.json cases/strict_protocol/9GF9/runtime.local.json
```

修改 `runtime.local.json` 中的路径：

| 配置 | 指向 |
| --- | --- |
| `stapep_python` | StaPep 环境的 Python |
| `amberhome` | AmberTools 根目录 |
| `esmfold_model` | 本地 ESMFold 模型目录 |
| `af3_python` | 改造 AF3 环境的 Python |
| `af3_runner` | 克隆仓库下 `upstream/StapleFold-v0.1.0/src/alphafold3/run_alphafold.py` 的绝对路径 |
| `model_dir` | 自行获取授权的 AF3 权重目录 |
| `graph_parameters_dir` | 新生成必须提供；指向匹配输入图的 `strict_manifest.json` 所在目录 |
| `stapep_module_paths` | 固定 StaPep 源码的父目录；可另含已核验的 OpenMM 覆盖安装路径 |

有额外 OpenMM 覆盖安装时，可用 `stapep_module_paths` 和 `stapep_environment` 配置，见主 README。路径均相对 runtime 文件的位置解析。不要提交包含个人环境配置或凭据的 runtime 文件。

## 5. 运行预测

在服务器/集群已分配的 GPU 资源中执行；本入口不会申请调度资源。

```bash
staplefold run --config cases/strict_protocol/9GF9/case.json \
  --runtime cases/strict_protocol/9GF9/runtime.local.json \
  --output runs/strict_9GF9_template --until template
```

去掉 `--until template` 可继续整个集成流程；需先补全该案例所需的 AF3 运行资源与受体输入。旧 9GF9 AF3 结果保留在 `cases/9GF9/`，其旧模板参数不是当前固定协议。

五例严格案例均为模板回归输入，没有受体 `context_input`。完成模板检查后，如果要运行完整预测，应先准备 AF3 运行资源；若目标是复合物，还须在完整案例中显式加入所需受体 context、MSA 和模板。例如：

```bash
# complete_case.json 已包含所需的严格化学图、参数设置及复合物上下文。
staplefold inspect --config complete_case.json
staplefold run --config complete_case.json \
  --runtime complete_runtime.json --output runs/new_prediction
```

五例示例中保留的 AF3 配置为 6 个种子 × 每种子 5 个样本；这只是后续预测的采样设置。本次五例回归止于模板，没有据此产生 30 个新 AF3 结构。结果的随机性和硬件差异可能影响输出，不承诺逐坐标复现。

历史 `cases/9GF9/context.json` 保留当时的受体序列、MSA 和二硫键信息；严格模板案例不自动引用它。自动数据库搜索分支尚未纳入本次验证。更多输入说明见 [INPUTS.md](INPUTS.md)。
