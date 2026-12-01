# 在 Linux 服务器部署 StapleFold

这是 `0.2.0.dev2` 研究预发布版。历史源码快照已经完成真实 StaPep → 改造 AF3 计算；本次命名迁移没有新增 GPU/MD 结果，也未在一台全新、无预装依赖的服务器上验证完整后端安装。以下把入口安装和需要单独准备的计算后端分开说明。已有部署升级时，请先阅读[命名迁移说明](NAMING_MIGRATION.md)。

## 1. 下载并安装统一入口

```bash
git clone https://github.com/LNan925/StapleFold.git
cd StapleFold
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install ".[test]"
staplefold --version
staplefold inspect --config examples/h4.json
python -m unittest discover -s tests -v
```

入口使用 Python 3.11+，配置与调度部分使用标准库。`.[test]` 另外安装轻量几何回归测试所需的 NumPy；只安装入口时可使用 `pip install .`。上述操作不会安装 StaPep、AF3、CUDA 或模型权重，也没有运行预测。

可以先做不需要模型环境的输入组装检查：

```bash
staplefold run --config examples/existing_template_demo.json \
  --output runs/prepare_demo --until prepare
```

该示例导入历史参考片段，只检查接口，不属于从序列生成模板的预测。

## 2. 准备 StaPep 后端

StaPep 和 AF3 使用不同环境，统一入口通过各自的 Python 调用它们。

- StaPep 上游：[dahuilangda/stapep_package](https://github.com/dahuilangda/stapep_package)。本项目审计的版本为 `0.3.0`，提交 `dcbb648a017ab59028aa4b5a0af8e3093b166c71`。
- 按该提交的上游安装说明准备 AmberTools、OpenMM、ParmEd、NumPy、pandas、RDKit、pytraj、Biopython、NetworkX、matplotlib、requests、PyTorch 和 transformers。不要把这些包装进 AF3 的 JAX 环境。
- 历史真实测试的 StaPep 解释器为 Python 3.10，另有匹配驱动的 OpenMM CUDA 覆盖环境。当前仓库没有把这个环境封装成已验证的通用安装器。
- ESMFold 初始化使用本地 Hugging Face/transformers 格式的模型目录，配置为 `esmfold_model`。模型须按其发布方许可单独获取。
- `amberhome` 指向含 `bin/tleap` 的 AmberTools 根目录。
- NLE–HRG 注册图后端还需要 `cases/9GF9/parameters_sp_planar/` 中匹配的完整参数。换序列、端帽或拓扑时，需要重新构建和审计参数。

可在准备好的 StaPep 环境中固定安装上游源码：

```bash
/absolute/stapep-env/bin/python -m pip install --no-deps \
  'git+https://github.com/dahuilangda/stapep_package.git@dcbb648a017ab59028aa4b5a0af8e3093b166c71'
/absolute/stapep-env/bin/python -c \
  'from stapep.molecular_dynamics import Simulation; import openmm, parmed, pytraj, torch, transformers'
```

`--no-deps` 不会准备上述科学计算依赖；需先按上游说明安装。`upstream/stapep-0.3.0/` 是包内容审计快照，省略了与本入口无关的通透性模型和示例数据，不是完整 Conda 环境。

## 3. 准备改造 AF3 后端与资源

必须使用本仓库的改造 AF3，官方未修改的 AF3 不包含本工作流需要的引导接口。

源码和原安装器位于：

以下为 `0.2.0.dev2` 的现行目录。旧配置中的 `af3_runner` 若仍指向旧目录，需要更新到实际新路径；原始历史报告中的路径不作回写。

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

**CCD 资源尚未随本预发布版分发。** 历史 `download_ccd.sh` 及其清单指向旧仓库的历史 release，2026-11-23 发布检查时该旧仓库 API 返回 404。本次保留资源清单的原始 URL，没有把它替换为当前仓库尚未发布的资源地址。安装器要求匹配的 CCD 归档；其原始归档 SHA-256 为 `7cefb8bce7adfcb16fc6b2b35cf366fa2c912b2e6cb25ca7b1bb32b2df1c477b`。来源文件和预期哈希见历史基础目录中的 `deployment/runtime_resources.json`、`ccd_download_manifest.json`。没有该资源时，可以先验证入口和输入组装；还不能按上述安装器完成实际 AF3 部署。

AF3 模型权重须通过 [Google DeepMind 的官方申请流程](https://github.com/google-deepmind/alphafold3#obtaining-model-parameters)获得，按其条款使用，不能从本仓库下载。`model_dir` 指向使用者自己的授权权重目录。

## 4. 配置本机路径

```bash
cp examples/runtime.example.json runtime.json
```

修改 `runtime.json` 中的路径：

| 配置 | 指向 |
| --- | --- |
| `stapep_python` | StaPep 环境的 Python |
| `amberhome` | AmberTools 根目录 |
| `esmfold_model` | 本地 ESMFold 模型目录 |
| `af3_python` | 改造 AF3 环境的 Python |
| `af3_runner` | 克隆仓库下 `upstream/StapleFold-v0.1.0/src/alphafold3/run_alphafold.py` 的绝对路径 |
| `model_dir` | 自行获取授权的 AF3 权重目录 |
| `graph_parameters_dir` | 仅完整化学图模式需要，必须匹配输入肽的参数目录 |

有额外 OpenMM 覆盖安装时，可用 `stapep_module_paths` 和 `stapep_environment` 配置，见主 README。路径均相对 runtime 文件的位置解析。不要提交包含个人环境配置或凭据的 runtime 文件。

## 5. 运行预测

在服务器/集群已分配的 GPU 资源中执行；本入口不会申请调度资源。

```bash
staplefold run --config examples/h4.json --runtime runtime.json \
  --output runs/h4
```

9GF9 的输入和参数路径模板已提供：

```bash
cp cases/9GF9/runtime.example.json cases/9GF9/runtime.local.json
# 填入本机环境和模型资源路径
staplefold inspect --config cases/9GF9/case.json
staplefold run --config cases/9GF9/case.json \
  --runtime cases/9GF9/runtime.local.json --output runs/9gf9
```

该配置为 6 个种子 × 每种子 5 个样本，共 30 个结构。结果的随机性和硬件差异可能影响输出，不承诺逐坐标复现。运行完成状态不等同于完整化学几何、准确性或结合能力验证。

受体可通过 AF3 context 输入。9GF9 附带预先获得的 MSA；自动数据库搜索分支尚未在本次工作中验证。更多输入说明见 [INPUTS.md](INPUTS.md)。
