# Deployment validation — 2026-10-20

This file records historical v0.1.0 observations. Original status strings,
commits, resource visibility and hashes below are retained as recorded; they
are not present-day deployment claims. The unified workflow's `0.2.0.dev2`
[naming migration](../../../docs/NAMING_MIGRATION.md) changes current interface
names without rerunning these GPU/installation experiments. New tool output
uses `STAPLEFOLD_*` markers; original evidence still contains `STAPLEDFOLD_*`.

Validation was performed in a newly created Conda environment on the
original Linux server. This is not yet validation on a separate machine.

Passed:
- AlphaFold 3 C++ extension rebuilt and package installed.
- Frozen CCD archive and all three resource hashes verified.
- CCD resources restored into the new environment.
- `pip check`: no broken requirements.
- Compiled extension and modified modules loaded from the new environment.
- JAX version: 0.4.34.
- Example SB0260_G0_20_24_N passed feature checks for seeds 1–6.
- Regenerated guidance matched the original NPZ arrays and dtypes exactly.
- Example bucket: 256.

Markers:
- STAPLEDFOLD_INSTALL_IMPORT_PASS
- STAPLEDFOLD_EXAMPLE_GUIDANCE_PASS

Fixes incorporated:
- Explicit ZLIB build dependency and CMake paths.
- Namespace-package resource directory discovery via __path__.

Outstanding:
- Separate-server validation only; GPU inference and all 30 output checks now passed.
- Installation validation on a separate server.
- Anonymous access to the CCD release depends on repository visibility.

The example uses supplied reference coordinates and is not evidence of
prediction without reference structural information.

Deployment tooling checks (local, 2026-10-20):
- Eleven synthetic download/output-integrity tests passed.
- Shell entry points passed Bash syntax checks.
- Recompressed CCD archive preserves all three original resource hashes.
- These checks do not execute the AF3 C++ parser or GPU inference locally;
  the server evidence described below now confirms GPU inference and output checks.

CCD release distribution (2026-10-20):
- All 17 uploaded asset sizes and GitHub server digests match the manifest.
- Authenticated download and assembly completed with CCD_DOWNLOAD_VERIFIED.
- Reassembled XZ SHA-256: 7cefb8bce7adfcb16fc6b2b35cf366fa2c912b2e6cb25ca7b1bb32b2df1c477b.
- Repository visibility remains private pending the owner's decision;
  anonymous access has not passed and is not claimed.

## v0.1.0 GPU evidence (2026-10-20)

Example SB0260_G0_20_24_N completed six seeds, five samples each, ten recycles,
bucket 256. Tested hardware: A100-SXM4-80GB, driver 580.126.09; Python 3.11.13,
JAX 0.4.34. This hardware is not a minimum VRAM specification.

Inference commit: bc6b3c672094dc7bdf737ed96d694afe280bb419.
Recovery checker commit: 0bd7341f794297046b02b6f610374ba5894d751e.
The initial checker rejected legal CIF comment preambles; the single-block parser
fix passed three compiled parser tests. Recovery rechecked existing predictions
without rerunning inference. Both STAPLEDFOLD_OUTPUT_INTEGRITY_PASS and
STAPLEDFOLD_RECOVERY_VALIDATION_PASS were returned.

Original evidence archive SHA-256:
`f629b834caaa481a17ca3efd9826def44371bda3cc21e1867174eff31dda67aa`.

[Output report](evidence/output_validation_20261020.json) records 95 output hashes:
90 sample files, three top-model files, ranking CSV and output terms.
[Provenance](evidence/validation_provenance_20261020.json) records source hashes.
Archive hash, input/guidance hashes, checker bytes and model-source hashes were
verified locally. Prediction files are not included in the archive: output
validation is server-produced evidence, not a second local parsing of predictions.
v0.1.0 adds documentation/evidence without model-source changes.

This validates installation and one example, not prediction accuracy, chemical
geometry, affinity, arbitrary inputs or reference-free prediction. Exact reference
structure provenance remains to be documented for scientific benchmarking.
No archival DOI has been assigned.
