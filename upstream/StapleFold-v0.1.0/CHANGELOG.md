# Changes

## Naming migration in the unified workflow — 2026-12-01

The enclosing workflow's `0.2.0.dev2` release corrects the StapleFold name in
this directory, deployment interfaces and documentation. Original evidence and
resource manifests retain their recorded contents. This is not a new v0.1.0
experiment or a change to its historical version/date. See the root
[migration guide](../../docs/NAMING_MIGRATION.md) and [changelog](../../CHANGELOG.md).

## v0.1.0 - 2026-10-20

- Freeze the paper-associated deployment example and citation metadata.
- Verify returned GPU evidence: six seeds, five samples each, 30 checked outputs.
- Record inference/checker commits separately and publish output hash manifest.
- No model-source changes; separate-server validation remains outstanding.

## Deployment update — 2026-10-20

- Unified deployment instructions and campaign-specific input limits.
- Added CCD download/publication, GPU validation and output integrity checks.
- Added synthetic tests for missing, corrupt, duplicate and inconsistent outputs.
- Installation and features passed; subsequent GPU evidence is recorded in v0.1.0.
- No model-source, inference-hyperparameter or chemistry changes.
