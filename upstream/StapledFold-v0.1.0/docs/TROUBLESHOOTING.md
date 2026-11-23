# Troubleshooting

| Symptom | Action |
| --- | --- |
| Missing ZLIB | Install zlib in new environment, set explicit CMake paths from install_linux.sh, resume build only. |
| CCD FileNotFoundError | Supply actual archive path or download_ccd.sh; do not rebuild. |
| Namespace __file__ is None | Use restore_ccd.py with converters.__path__. |
| Flax/Optax/Orbax conflicts | Check environment selection and deployment requirements; do not upgrade original JAX. |
| No JAX GPU | Check allocation, CUDA_VISIBLE_DEVICES, nvidia-smi and driver compatibility. |
| Guidance mismatch | Preserve input/reference/CCD/logs; do not bypass assertions or reuse old NPZ. |
| Existing path rejected | Preserve it; choose a new path or continue only diagnosed failed step. |
| Resource URL 404 | Check repository access and release assets; private repositories require GH_TOKEN or a supplied verified archive. |

Keep failed logs and build directories. Build failure does not require dependency
reinstallation. After wheel installation, restore CCD and check imports separately.
Output failure does not automatically justify rerunning all seeds; diagnose first.
