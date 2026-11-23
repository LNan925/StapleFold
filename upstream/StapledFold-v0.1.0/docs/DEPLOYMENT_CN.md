# 从零部署 StapledFold

原服务器的新环境已通过安装、CCD 校验、pip check、模块来源检查，以及六种子特征和
guidance 数组复现。完整 GPU 推理（6 个种子，每个 5 个采样）及全部 30 个输出的完整性检查已通过；跨服务器验证尚未完成。论文引用请固定 v0.1.0，证据见 deployment/VALIDATION.md。

## 下载和安装

使用根目录 README 的 quick start。CCD Release 发布前可能返回 404；可使用作者
提供的相同 SHA-256 压缩包，不能换成任意 CCD。权重按 AF3 官方流程申请，准备绝对
路径，不上传到本仓库。示例关闭数据库检索，输入已准备 MSA、模板和自定义 CCD。
原始新序列的数据检索、模板与参考结构准备不在本教程的自动流程内。

`deployment/install_linux.sh 新环境绝对路径 CCD压缩包绝对路径` 创建环境、编译 C++、
恢复资源并执行 CPU 检查。环境路径必须不存在。CONDA_EXE 可指定 conda 程序。
需访问 Conda/PyPI 及 CMake 中固定版本的 GitHub 源码。编译并行度默认 4，可设置
CMAKE_BUILD_PARALLEL_LEVEL。成功标记 STAPLEDFOLD_INSTALL_IMPORT_PASS。

## CPU 检查

`deployment/check_example.sh 环境绝对路径 新工作目录` 重建 guidance 并比较全部数组和
dtype。成功标记 STAPLEDFOLD_EXAMPLE_GUIDANCE_PASS。不要指向已完成的案例目录。

## GPU 验证

`deployment/run_validation.sh 环境绝对路径 权重绝对路径 新运行目录` 检查 GPU、
源码哈希和模块来源，然后运行特征、推理和输出检查。用 CUDA_VISIBLE_DEVICES 指定
可用 GPU；在调度器内应保留其分配的设备设置。

运行目录保存 validation.log、runtime.json、pip_freeze.txt、nvidia_smi.txt、work 和
predictions。成功生成 output_validation.json、COMPLETE.txt、evidence.tar.gz；失败
保留所有内容并写 FAILED.txt，不自动重跑。目录存在不等于运行完成。

完整性要求：每个种子有 5 个采样，CIF 可解析且坐标有限，置信 JSON 可解析，排名无
重复/遗漏，最高排名模型与顶层模型一致。没有进行几何、准确性或亲和力验收。

保存代码 commit、输入哈希、权重来源、CCD 版本和报告。不同设备预测数值可能有差异，
不要求预测 CIF 与旧服务器逐字节一致；guidance 数组一致是独立的特征映射检查。
