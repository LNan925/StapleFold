# Deployment entry points

For the current unified workflow, start with the repository-root
[installation guide](../../../docs/INSTALL.md). These are specialized tools
derived from the historical AF3 example; see their
[Chinese scope and usage guide](../docs/DEPLOYMENT_CN.md).

- download_ccd.sh / download_ccd.py: download fixed chunks, verify and assemble CCD.
- install_linux.sh: create environment, build C++, restore CCD, check imports.
- check_example.sh: CPU features and exact guidance comparison.
- run_validation.sh: GPU preflight, features, 30 samples, output checks and evidence.
- run_installed_inference.sh: prepared-input inference using installed modules.
- validate_outputs.py: output integrity; no geometry or accuracy acceptance gate.

See [VALIDATION.md](VALIDATION.md) for historical results and the root
[migration guide](../../../docs/NAMING_MIGRATION.md) for changed names.
The original CCD manifest and URL are retained as provenance; this migration
does not provide a new resource download. Keep model parameters outside Git.
