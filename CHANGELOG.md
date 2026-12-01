# Changelog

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

The frozen `upstream/StapledFold-v0.1.0/` tree is historical modified AF3 code,
not the unified workflow's current version or a new joint-training checkpoint.
