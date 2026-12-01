# StapleFold 历史 AF3 部署工具

当前统一工作流的下载和安装请使用仓库根目录的[安装说明](../../../docs/INSTALL.md)，引用使用根目录 [CITATION.cff](../../../CITATION.cff)。本页说明历史 v0.1.0 AF3 示例的专用工具，不是当前统一入口的完整部署流程。工具的名称与输出标记已经随 `0.2.0.dev2` 订正，迁移范围见[命名说明](../../../docs/NAMING_MIGRATION.md)。

历史原服务器的新环境已通过安装、CCD 校验、pip check、模块来源检查，以及六种子特征和 guidance 数组复现。该版本的完整 GPU 推理（6 个种子，每个 5 个采样）及全部 30 个输出的完整性检查已通过；跨服务器验证尚未完成。证据见 [deployment/VALIDATION.md](../deployment/VALIDATION.md)。命名迁移没有重新运行这些计算。

## 下载和安装

使用当前仓库根目录的[安装说明](../../../docs/INSTALL.md)。历史 CCD Release 在 2026-11-23 发布检查时返回 404；本次未重新发布资源。若已持有来源明确且哈希匹配的归档，可使用相同 SHA-256 压缩包，不能换成任意 CCD。权重按 AF3 官方流程申请，准备绝对
路径，不上传到本仓库。示例关闭数据库检索，输入已准备 MSA、模板和自定义 CCD。
原始新序列的数据检索、模板与参考结构准备不在本教程的自动流程内。

`deployment/install_linux.sh 新环境绝对路径 CCD压缩包绝对路径` 创建环境、编译 C++、
恢复资源并执行 CPU 检查。环境路径必须不存在。CONDA_EXE 可指定 conda 程序。
需访问 Conda/PyPI 及 CMake 中固定版本的 GitHub 源码。编译并行度默认 4，可设置
CMAKE_BUILD_PARALLEL_LEVEL。当前工具的成功标记为 STAPLEFOLD_INSTALL_IMPORT_PASS。

## CPU 检查

`deployment/check_example.sh 环境绝对路径 新工作目录` 重建 guidance 并比较全部数组和
dtype。当前工具的成功标记为 STAPLEFOLD_EXAMPLE_GUIDANCE_PASS。不要指向已完成的案例目录。

## GPU 验证

`deployment/run_validation.sh 环境绝对路径 权重绝对路径 新运行目录` 检查 GPU、
源码哈希和模块来源，然后运行特征、推理和输出检查。用 CUDA_VISIBLE_DEVICES 指定
可用 GPU；在调度器内应保留其分配的设备设置。

直接调用 prepared-input 启动器时，首选设置 `STAPLEFOLD_PYTHON`；旧 `STAPLEDFOLD_PYTHON` 仅作为回退。统一入口使用 `runtime.af3_python`。此目录的脚本相对路径以 `upstream/StapleFold-v0.1.0/` 为起点。

运行目录保存 validation.log、runtime.json、pip_freeze.txt、nvidia_smi.txt、work 和
predictions。成功生成 output_validation.json、COMPLETE.txt、evidence.tar.gz；失败
保留所有内容并写 FAILED.txt，不自动重跑。目录存在不等于运行完成。

完整性要求：每个种子有 5 个采样，CIF 可解析且坐标有限，置信 JSON 可解析，排名无
重复/遗漏，最高排名模型与顶层模型一致。没有进行几何、准确性或亲和力验收。

保存代码 commit、输入哈希、权重来源、CCD 版本和报告。不同设备预测数值可能有差异，
不要求预测 CIF 与旧服务器逐字节一致；guidance 数组一致是独立的特征映射检查。
