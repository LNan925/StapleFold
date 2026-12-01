# StaPep source collection for the fixed template protocol

StapleFold `0.3.0.dev0` uses this source collection for
`stapep_ff14sb_esmfold_1ns_v1`. The template implementation imports the recorded
StaPep `PrepareProt` and `Simulation` code through `runtime.stapep_module_paths`;
it does not silently substitute a separately installed StaPep version.

## Contents and provenance

The public distribution contains 27 original files:

- `SOURCE_MANIFEST.json`;
- ten Python files under `stapep/`;
- sixteen PREPIN/FRCMOD assets under `stapep/templates/` for AIB, NLE, PR3,
  PR5, PR8, PS3, PS5 and PS8.

This README is an additional publication note, not an original collected file.
The original manifest is retained without changing its hashes or file list.
Its `all_files` field records the original local collection, including two
permeability-model binaries that are not needed for the strict template workflow
and are not bundled here. It is not the public distribution manifest; use the
repository-root `RELEASE_MANIFEST.json` for the files actually released.

The recorded source URLs point to the upstream `master` branch, while SHA256
values identify the actual collected bytes. The manifest does not establish a
new immutable Git commit. Do not attribute this collection to the older
`upstream/stapep-0.3.0` snapshot's commit merely because both derive from StaPep.
The strict protocol separately pins seven Python source hashes in its code and
each case's `strict_manifest.json`.

## Runtime and scope

The strict template call path does not require the permeability-model binaries.
Other optional standalone StaPep analysis functions may require resources absent
from this distribution; this directory is not a complete replacement for the
upstream package or a prepared Conda environment.

Prepare AmberTools, OpenMM, the scientific Python dependencies and local ESMFold
resources separately. The uniform entry-point wheel does not install these
backends, copy this source collection into its package, or download model weights.
Follow the root [installation guide](../../docs/INSTALL.md) and
[template protocol](../../docs/TEMPLATE_PROTOCOL.md).

This collection contains no separate LICENSE or setup.py defining a new license
version. Preserve the upstream attribution and consult the root
[third-party notices](../../THIRD_PARTY_NOTICES.md); no new license version is
inferred from the older snapshot's metadata.
