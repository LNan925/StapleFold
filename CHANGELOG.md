# Changelog

## 0.3.0.dev1 — 2026-12-01

- Reject malformed E/Z reference indices and ambiguous substituent definitions before starting the physical backend; require a versioned reference hash in new schema-2 manifests.
- Preserve the historical graph hash and exact five-case schema-1 identity bindings without rewriting their original parameter or regression records.
- Reject repeated atoms, collapsed bonds, collinear projections and nonfinite geometry instead of classifying an undefined torsion as Z.
- Reject standard/protonation/cap residue alias collisions and derive required ff14SB audit positions from registered chemical identities rather than the custom-residue dictionary.
- Include validation helper hashes in new provenance. The fixed simulation and representative-frame methods are unchanged; running jobs must keep their original release directories and resume fingerprints.

See [input validation repair and migration](docs/STRICT_INPUT_AUDIT.md).

## 0.3.0.dev0 — 2026-12-01

- Make `stapep_ff14sb_esmfold_1ns_v1` the required protocol for newly generated templates.
- Require complete registered chemistry and a graph-bound split-residue parameter manifest; reject legacy whole-peptide and RDKit/sequence initialization paths.
- Pin audited upstream PrepareProt/Simulation sources and preserve ESMFold, construction, minimization, trajectory and representative-frame provenance.
- Preserve actual terminal caps/protonation; check topology, hydrogen counts, ff14SB parameters, chirality and E/Z before accepting templates.
- Allow one audited sidechain-only reconstruction for a supported declared E/Z crosslink when plain minimization fails only that stereochemistry check.
- Preserve upstream real-frame selection without extra restraints or post-MD minimization.
- Add five portable template-only examples and regression validation. Historical outputs and paused campaigns are retained.

The five template runs and 37-test record belong to the validated candidate
snapshot identified by its 126-entry source manifest. This release integrates
that protocol with the existing GitHub naming/compatibility fixes; it does not
report a new AF3 experiment. Release CPU/package checks and the deployment/source
comparison are recorded separately in `validation/publication_checks_030.json`
and `validation/repository_cluster_sync_030.json`.

Two malformed-input validation gaps remain documented in
[STRICT_INPUT_AUDIT.md](docs/STRICT_INPUT_AUDIT.md). They do not affect the five
audited manifests. The deployed protocol implementation is preserved for this
sync; passing those cases does not establish protection against arbitrary new
inputs or validate new chemistry.

## 0.2.0.dev2 — 2026-12-01

Use the correct StapleFold name in current source paths and deployment interfaces.

- Rename the historical implementation directory to `upstream/StapleFold-v0.1.0`
  and its `scripts/run_staplefold_inference.sh` launcher; update current references.
- Use `STAPLEFOLD_PYTHON` in legacy launchers, with the previous environment
  variable as a fallback. The unified entry point still uses `runtime.af3_python`.
- Write `STAPLEFOLD_*` success markers in newly generated reports and logs;
  preserve the original spelling and bytes of historical evidence.
- Correct nested software names and citation links, and direct installation
  readers to the current root guide rather than the historical repository.
- Document external path updates, source-hash resume behavior and historical
  provenance in `docs/NAMING_MIGRATION.md` and `NAMING_MIGRATION.json`.

This is a naming and interface migration, with no new GPU/MD experiment or
predictive-accuracy claim. Old directory/script names are not retained as aliases;
existing external commands and runtime paths must be updated for new runs.

## 0.2.0.dev1 — 2026-12-01

Runtime compatibility and explicit template controls for the unified workflow.

- Allow AF3 featurization to omit only the guided peptide's last-residue `OXT`;
  other missing or unexpected heavy atoms remain errors.
- Add a strict boolean `guidance.enabled` switch, defaulting to `true`, and
  record its value in feature/inference summaries. Disabling it affects local
  V9 guidance only; ordinary AF3 templates, chemical inputs and context remain.
- Add finite `template.timestep_fs` values in `(0, 2]` for the registered graph
  backend, defaulting to 2 fs. The simulated duration is steps × timestep.
- Add `template.esmfold_parent_map` for explicit canonical-parent choices during
  registered-graph ESMFold initialization. The registered chemistry and AF3
  residue identities are unchanged; unused or invalid map keys are rejected.
- Classify registered backbone amides from graph connectivity. Secondary amides
  retain trans checks; tertiary amides permit cis/trans with final planarity
  checks. This is a geometry policy, not an assignment of experimental state.
- Keep strict trajectory heavy-bond QC as the default. The explicit
  `template.temporal_bond_policy="thermal"` option permits only bounded,
  infrequent short excursions; final minimized-template QC remains strict.
- Fix graph-template handling of the existing single-bond 9GF9 registration
  and check double-bond stereo metadata before using it.
- Add lightweight regression coverage and an optional NumPy test dependency;
  CPU CI installs the test extra on Python 3.11 and 3.12.

This update does not add new GPU/MD results or establish predictive accuracy.
The H4 and 9GF9 evidence below belongs to earlier source snapshots. External
model weights, a compatible full CCD and separately installed heavy backends
remain required; full installation on a clean server remains unvalidated.

## 0.2.0.dev0 — 2026-11-23

Research prerelease of the unified StapleFold workflow.

- Configurable StaPep → modified AF3 entry point, single cases and sequential batches.
- Configurable paths, chain IDs, seeds, sample counts, recycles and receptor context.
- Stage receipts, input/source hashes, preserved failed attempts and checked resume.
- Registered full molecular graph backend with sequence-built ESMFold / StaPep templates.
- NLE–HRG / ACE / CONH2 example for 9GF9, with audited whole-peptide parameters.
- Server setup guide, example runtime files, CPU interface CI and third-party notices.
- H4 end-to-end GPU smoke evidence and 9GF9 30-model raw output / geometry reports.

Known limitations: external model weights and full CCD are required; the legacy
CCD download location is unavailable in the publication check. Installation of
the combined package on an entirely clean server has not been validated. The
9GF9 run contains 10/30 models with local bond deviations above 0.2 Å; execution
and integrity success do not mean full chemical validity. Automatic receptor
database searches and universal noncanonical chemistry are not validated here.

The historical modified AF3 tree, now located at `upstream/StapleFold-v0.1.0/`,
is not the unified workflow's current version or a new joint-training checkpoint.
The `0.2.0.dev2` naming migration is recorded separately from this historical
release; the original source inventory and validation reports are retained.
