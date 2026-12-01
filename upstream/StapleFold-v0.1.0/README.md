# StapleFold - historical v0.1.0 implementation

Modified AlphaFold 3 inference for stapled peptides, with covalent bond-order
features and reference-coordinate fragment guidance.

This directory contains the historical v0.1.0 implementation with the naming
and deployment-interface corrections recorded in the unified workflow's
`0.2.0.dev2` release. It is not the current unified entry point or an unchanged
copy of every historical file. See the [naming migration](../../docs/NAMING_MIGRATION.md)
and [path/hash record](../../NAMING_MIGRATION.json).

## Install the current workflow

Use the repository-root [Linux installation guide](../../docs/INSTALL.md)
and [README](../../README.md). They describe the current repository, unified
entry point, separate StaPep/AF3 runtimes, model weights and compatible CCD
requirements. The historical CCD resource URL is retained for provenance;
this naming migration does not publish that resource at a new URL.

The `deployment/` scripts remain specialized tools for this historical AF3
example. They do not replace `staplefold run`. Other `scripts/` tools except
`round2_guidance/` are historical campaign scripts and may contain old server paths.

- [Deployment-tool scope](docs/DEPLOYMENT_CN.md)
- [Historical generator input contract](docs/INPUTS.md)
- [Troubleshooting](docs/TROUBLESHOOTING.md)
- [Historical CCD resource provenance](docs/RESOURCES.md)

The prepared-input launchers now use `STAPLEFOLD_PYTHON`, with the previous
environment variable accepted as a fallback. The named script is
`scripts/run_staplefold_inference.sh`; the old script filename and directory
are not provided as aliases. Use the migration guide to update external calls.

## Historical validation

The original Linux server passed fresh-environment installation, exact guidance
reproduction and GPU inference for six seeds x five samples. All 30 outputs
passed the corrected integrity checker. These are v0.1.0-era results, not new
results from the naming migration; see [the dated evidence](deployment/VALIDATION.md).
Separate-server installation remains unverified. The original A100 80 GB
hardware is not a minimum VRAM specification.

The specialized validation script requests six seeds, five samples each and ten
recycles. Its new `STAPLEFOLD_FULL_VALIDATION_PASS` marker means output checks
passed, not chemical accuracy or biological function. Historical evidence keeps
the marker spelling that was actually produced. No automatic retries are performed.

## Historical generator limits

The supplied generator requires chain A as the guided peptide, one extra covalent
pair, seeds 1-6 and matching reference coordinates. It is not a general sequence
converter. Read the input contract. Reference guidance must be disclosed in
benchmarking; this example is not evidence of reference-free prediction.

## Attribution and citation

This modifies AlphaFold 3 and is not an official DeepMind release. Retain its
[code license](src/alphafold3/LICENSE), notices, weight and output terms.
Modifications are subject to upstream CC BY-NC-SA 4.0 terms. Weights are excluded.
Cite the original AF3 publication and the exact StapleFold source commit.
For the current unified workflow, use the [root citation metadata](../../CITATION.cff).
The nested [CITATION.cff](CITATION.cff) retains the historical version `0.1.0`
and date; no current-repository `v0.1.0` release URL or archival DOI is asserted.
See [historical changes and the naming note](CHANGELOG.md).
