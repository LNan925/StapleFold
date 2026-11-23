# AF3-Staple clean source manifest

Created at: Tue Jul  7 04:33:39 PM CST 2026
Created by: login@login-MZ73-LM1-000

Original AF3 copied from:

```text
/home/login/Documents/pycharmprojects/zhr/alphafold3
```

Clean project root:

```text
/data/LN_project/af3_staple_clean
```

Copied with exclusions:

```text
.git
models
output
__pycache__
```

Model weights are NOT copied. Use original model_dir when running:

```text
/home/login/Documents/pycharmprojects/zhr/alphafold3/models
```

Initial clean backup:

```text
backups/alphafold3_CLEAN_ORIGINAL_before_AF3_Staple_patch_20260707_163302.tar.gz
```

## AF3-Staple patch 1: extraCovalentAtomPairs input interface

Status: SUCCESS

Modified file:

```text
src/alphafold3/src/alphafold3/common/folding_input.py

Purpose:

```text
Allow AlphaFold JSON root field extraCovalentAtomPairs.
Parse each item into Input.extra_covalent_atom_pairs.
Preserve the field in Input.to_json().

Verified by:

```text
EXTRA_COV_PARSE_TEST_OK
parse test exit code = 0

## AF3-Staple patch 2: extra cov token features

状态：成功

修改文件：
src/alphafold3/src/alphafold3/model/features.py
src/alphafold3/src/alphafold3/model/pipeline/pipeline.py

作用：
把 Input.extra_covalent_atom_pairs 传入 batch。
新增 extra_cov_token_pair_mask 和 extra_cov_token_target_dist。
目前只传递特征，不修改 diffusion。

验证：
TOKEN_FEATURES_EXTRA_COV_OK
第18步退出码 = 0

## AF3-Staple patch 3: extra cov batch mapping

状态：成功

验证对象：
9GFC B4 C9 -- B8 C2

验证结果：
B 4 C9 -> token_rows=[96]
B 8 C2 -> token_rows=[109]
extra_cov_token_pair_mask.nonzero = [[96, 109], [109, 96]]
extra_cov_token_target_dist[96,109] = 1.500
extra_cov_token_target_dist[109,96] = 1.500
9GFC_EXTRA_COV_BATCH_MAPPING_OK

输出文件：
results/9GFC/extra_cov_batch_mapping_seed1_v2.npz

说明：
extraCovalentAtomPairs 已经从 JSON 输入进入 batch token 特征。
目前仍未修改 diffusion_head.py，因此还不会影响预测坐标。

## AF3-Staple patch 4: diffusion fragment guidance import

状态：成功

修改文件：
src/alphafold3/src/alphafold3/model/network/diffusion_head.py

新增函数：
apply_af3_staple_fragment_guidance
_af3_staple_kabsch_row_vector
_af3_staple_transform_row_vector

说明：
加入 clean 版 root-weighted fragment projection guidance。
默认关闭。
只有设置 AF3_STAPLE_FRAGMENT_GUIDANCE_ENABLE=1 和 AF3_STAPLE_FRAGMENT_GUIDANCE_NPZ 后才生效。

不包含：
endpoint-only guidance
V10 topology guidance
V11 frame guidance
group crosslink correction
relative encoding

验证：
DIFFUSION_HEAD_AF3_STAPLE_IMPORT_OK
第27步退出码 = 0

## AF3-Staple patch 5: fragment guidance smoke test

状态：成功

验证对象：
9GFC root-weighted r6 fragment guidance NPZ

验证结果：
enable=0 max_abs_delta = 0.0
enable=1 max_abs_delta > 0
AF3_STAPLE_FRAGMENT_GUIDANCE_SMOKE_OK
第28步退出码 = 0

说明：
apply_af3_staple_fragment_guidance 可以正确读取真实 9GFC NPZ。
关闭时不改变坐标。
开启时会移动 target fragment 原子。

## AF3-Staple maintenance: OUTPUT_TERMS_OF_USE.md

状态：已补齐

原因：
clean AF3 推理已经完成，但写输出阶段需要读取：
src/alphafold3/OUTPUT_TERMS_OF_USE.md

处理：
从旧 AF3-HF3 package 的同名位置复制 OUTPUT_TERMS_OF_USE.md 到 clean AF3 package。

说明：
这不是模型逻辑修改，不影响 extraCovalentAtomPairs、batch mapping 或 fragment guidance。

## AF3-Staple patch 6: seed1 strict old V9.3B success

状态：成功

成功配置：
AF3_HF3_EXTRA_COV_ENABLE=0
AF3_HF3_V9_ENABLE=1
AF3_HF3_V9_SCHEDULE=late_window
AF3_HF3_V9_LATE_WINDOW_START=0.40
AF3_HF3_V9_BETA_MAX=0.400
AF3_HF3_V9_MAX_STEP=1.00
AF3_HF3_V9_LOCAL_FRAME=0
AF3_HF3_V9_GROUP_CROSSLINK_ENABLE=0

说明：
之前失败原因是参数没有严格复刻旧 af3_hf3_gu 的 V9.3B root-weighted-r6。
当前 seed1 已复现成功，可以进入 6 seeds。
