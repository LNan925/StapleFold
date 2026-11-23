# Deployment entry points

Start with [root quick start](../README.md) or [????](../docs/DEPLOYMENT_CN.md).

- download_ccd.sh / download_ccd.py: download fixed chunks, verify and assemble CCD.
- install_linux.sh: create environment, build C++, restore CCD, check imports.
- check_example.sh: CPU features and exact guidance comparison.
- run_validation.sh: GPU preflight, features, 30 samples, output checks and evidence.
- run_installed_inference.sh: prepared-input inference using installed modules.
- validate_outputs.py: output integrity; no geometry or accuracy acceptance gate.

See VALIDATION.md for observed results. Private repositories require collaborator
access and GH_TOKEN for resource download. Keep model parameters outside Git.
