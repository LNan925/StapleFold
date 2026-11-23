# StapledFold

Modified AlphaFold 3 inference for stapled peptides, with covalent bond-order
features and reference-coordinate fragment guidance.

**Version: v0.1.0.** Fresh-environment installation, exact guidance reproduction,
and GPU inference (6 seeds x 5 samples) passed on the original Linux server.
All 30 outputs passed the corrected integrity checker. Separate-server installation
remains unverified. See [validation](deployment/VALIDATION.md).

Paper-associated version: [v0.1.0](https://github.com/LNan925/StapledFold/releases/tag/v0.1.0).

## Start here

- [中文部署教程](docs/DEPLOYMENT_CN.md)
- [Input contract](docs/INPUTS.md)
- [Troubleshooting](docs/TROUBLESHOOTING.md)
- [CCD resource](docs/RESOURCES.md)

Use `deployment/` entry points. Other `scripts/` tools except `round2_guidance/`
are historical campaign scripts and may contain old server paths.

## Linux quick start

Requires Linux x86_64, Conda, Bash, Git, Python 3 and internet for dependencies and
CMake source downloads. Obtain weights separately through the
[official AF3 process](https://github.com/google-deepmind/alphafold3#obtaining-model-parameters).
The original server had an A100 80 GB; this is not a minimum VRAM specification.

```bash
git clone https://github.com/LNan925/StapledFold.git
cd StapledFold
git checkout v0.1.0
set -o pipefail
bash deployment/download_ccd.sh "$HOME/StapledFold-resources/ccd.tar.xz"
bash deployment/install_linux.sh "$HOME/conda-envs/stapledfold" \
  "$HOME/StapledFold-resources/ccd.tar.xz" 2>&1 | tee install.log
bash deployment/check_example.sh "$HOME/conda-envs/stapledfold" \
  "$HOME/StapledFold-example-check" 2>&1 | tee feature_check.log
```

The CCD release is access-controlled with the repository; private repositories
require collaborator access and GH_TOKEN for resource download. See resource instructions.
Existing environment/work paths are refused. Stop at the first error and keep logs.
After CPU checks pass, allocate a GPU and use a new run directory:

```bash
CUDA_VISIBLE_DEVICES=0 bash deployment/run_validation.sh \
  "$HOME/conda-envs/stapledfold" \
  /absolute/path/to/authorized/af3/model_parameters \
  "$HOME/StapledFold-gpu-validation"
```

This runs six seeds, five samples each, ten recycles. It is a full inference job.
STAPLEDFOLD_FULL_VALIDATION_PASS means output checks passed, not chemical accuracy
or biological function. No automatic retries are performed.

## Your own inputs

The supplied generator requires chain A as the guided peptide, one extra covalent
pair, seeds 1–6 and matching reference coordinates. It is not a general sequence
converter. Read the input contract. Reference guidance must be disclosed in
benchmarking; this example is not evidence of reference-free prediction.

## Attribution

This modifies AlphaFold 3 and is not an official DeepMind release. Retain its
[code license](src/alphafold3/LICENSE), notices, weight and output terms.
Modifications are subject to upstream CC BY-NC-SA 4.0 terms. Weights are excluded.
Cite the original AF3 publication and the exact StapledFold commit. CITATION.cff
contains software citation metadata; no paper/archival DOI is assigned here.
See [changes](CHANGELOG.md).
