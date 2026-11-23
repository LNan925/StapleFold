# Changelog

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
