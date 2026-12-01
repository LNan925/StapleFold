# Source and resource provenance

## License scope

The new StapleFold workflow code and its modifications are distributed under
CC BY-NC-SA 4.0, matching the modified AF3 source. The root `LICENSE` preserves
that license text. This does not replace any third-party licenses or the AF3
model parameter / output terms. No model parameters are included.

Original AlphaFold 3 copyright notices, the code license, and
`WEIGHTS_TERMS_OF_USE.md`, `WEIGHTS_PROHIBITED_USE_POLICY.md`, and
`OUTPUT_TERMS_OF_USE.md` are preserved in
`upstream/StapleFold-v0.1.0/src/alphafold3/`. AlphaFold 3 is originally developed
by Google DeepMind and Isomorphic Labs. This workflow changes input assembly,
atom mapping, template generation and inference-time guidance; it is not a new
jointly trained AF3 checkpoint.

Historical StaPep package snapshot source: <https://github.com/dahuilangda/stapep_package>, commit
`dcbb648a017ab59028aa4b5a0af8e3093b166c71`. The upstream `setup.py` at that commit
declares `License :: OSI Approved :: Apache Software License`; the inspected
upstream tree does not contain a separate LICENSE file. The exact upstream
metadata is preserved in `licenses/STAPEP_UPSTREAM_SETUP.txt`. We do not
relicense StaPep under the root AF3-derived license or infer a specific Apache
license version from that classifier. StaPep's publication is
<https://doi.org/10.1021/acs.jcim.4c01718>.

## Source snapshots and scientific resources

The modified AlphaFold 3 implementation is based on the historical v0.1.0
snapshot, now located at `upstream/StapleFold-v0.1.0`. The `0.2.0.dev2` naming
migration changes directory and launcher names, public documentation, and
deployment interface labels; the entire directory is therefore not described as
an unchanged frozen snapshot. Original evidence, resource manifests and the
initial `SOURCE_INVENTORY.json` remain historical records. `NAMING_MIGRATION.json`
records the old/new path mapping and file hashes; `RELEASE_MANIFEST.json` records
the current release. See [migration details](docs/NAMING_MIGRATION.md).
Its license, notices, weight terms and output terms remain applicable. AF3
weights are neither bundled nor downloaded by this package. The runtime must
point to an authorized weight installation.

`src/staplefold/backends/token_mapping.py` and `outputs.py` derive from the inspected
historical modified-AF3 mapping and output-integrity utilities. The latter's new
success status uses the StapleFold spelling after the naming migration; original
reports retain their recorded spelling. `template.py` and
`reference.py` were extracted from the existing project StaPep template worker;
the reproducible extraction and the original scripts are retained in `audit/`.
Numerical topology/geometry/QC routines are retained while campaign-specific
controllers, manifests, paths and array dimensions were removed.

The upstream StaPep package is an external runtime dependency. Its inspected
source commit is `dcbb648a017ab59028aa4b5a0af8e3093b166c71` (version 0.3.0).
The package snapshot is retained for audit under `upstream/stapep-0.3.0`.
Unrelated permeability models, notebooks, example datasets and Python caches
are excluded from this Git publication; the original local collection remains
unchanged. Install StaPep separately from its upstream source.

The CCD subset and force-field files in `src/staplefold/assets/` were copied from
the project's existing cluster deployment, rather than generated or re-fitted
for this integration. `SOURCE_INVENTORY.json` records the initial source
snapshot; the integration's own run manifests record hashes of code and assets.
These computational resources do not by themselves establish experimental
validation of their chemistries.

`cases/9GF9/parameters_sp_planar/` contains sequence-specific GAFF2 / AM1-BCC
single-point assets with an explicitly recorded ff14SB ARG analogue central
guanidinium improper. Parameter provenance, source hashes and the override are
retained. These assets are not a universal force field for arbitrary sequences.
RCSB 9GF9 experimental coordinates were used only for post-prediction assessment,
not to generate the sequence-built input template. Receptor MSA was obtained
separately using the ColabFold service.

ESMFold, AmberTools, OpenMM, RDKit, PyTorch, transformers, JAX and scientific
databases remain separate third-party resources subject to their respective
licenses. Full CCD, search databases, ESMFold weights, AF3 weights and local
environment directories are not bundled. AF3-generated example outputs in
release attachments retain the AF3 output and parameter terms, which are also
preserved in the raw CIFs and the source tree.

## Strict template protocol source and parameters

`upstream/stapep-notebook-20261201/` is a separate source collection used by
`stapep_ff14sb_esmfold_1ns_v1`, introduced in StapleFold `0.3.0.dev0`. Its original
`SOURCE_MANIFEST.json` records collected file hashes and the available source
URLs. Those URLs use the upstream `master` branch; no new immutable Git commit
is established by that manifest. The historical `dcbb648...` commit above must
not be attributed to this newer collection.

The distributed collection consists of 27 original files: ten Python sources,
sixteen residue PREPIN/FRCMOD assets and the source manifest. The additional
[README](upstream/stapep-notebook-20261201/README.md) documents this distribution.
The original manifest's `all_files` field is a collection inventory, not a claim
that every recorded file is bundled. The permeability-model binaries recorded
there are unnecessary for the strict template workflow and are not distributed.
The published source/parameter bytes retain their recorded hashes; this is not
a complete standalone StaPep installation or a model environment.

This newer collection contains no separate LICENSE or setup.py establishing a
new license version. Its origin and the existing upstream attribution are
preserved; this release does not infer a specific Apache version from the older
package classifier or relicense the new StaPep collection under the root
AF3-derived license.

`cases/strict_protocol/` contains the native StaPep residue assets and split-residue
AM1-BCC assets used in the five-case template pilot. Each `strict_manifest.json`
binds a complete chemical graph, the parameter bytes and the pinned StaPep
source files. These are graph-specific parameter bundles, not whole-peptide
GAFF2 parameters or universally validated parameters for arbitrary chemistry.
The original five-case source/evidence manifests remain unchanged under
`validation/strict_protocol_20261201/`; the release/deployment comparison and
new package checks are recorded separately. This software sync does not report
new AF3 predictions or a universal validation of malformed inputs; see the
[input audit](docs/STRICT_INPUT_AUDIT.md).
