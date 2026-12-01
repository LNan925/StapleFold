# Local geometry guidance ablation

Set `"guidance": {"enabled": false}` in a case configuration and run the normal entry point:

```
staplefold run --config case.json --runtime runtime.json --output new_run
```

The default is `true`, and the value must be a JSON boolean. Disabling this switch changes only `AF3_HF3_V9_ENABLE` in the guidance environment. StaPep template generation, the peptide AF3 template (`template.use_af3_template`), userCCD, MSA/context, and `extraCovalentAtomPairs` still follow the normal pipeline. Feature construction and guidance-file integrity checks remain enabled. This switch is therefore a local V9 guidance ablation, not an unconstrained official-AF3 baseline.

From `0.3.0.dev0`, newly generated templates use the fixed
[`stapep_ff14sb_esmfold_1ns_v1` protocol](TEMPLATE_PROTOCOL.md). Turning guidance
off does not select a legacy template backend or change that protocol.

By default, the command executes template -> prepare -> features -> predict. `--until` can stop earlier, and `--resume` can reuse completed stages whose hashes match. `events.jsonl`, stage receipts and the final `status.json` show which stages actually completed. Feature summaries and `predict/attempt_*/invocation.json` record `guidance_enabled` explicitly.

For a paired full-versus-ablation comparison, freeze and reuse the same generated template, chemical inputs, context, seeds, sample counts, recycle counts and other settings. Use separate output directories; changing a configuration in an existing run is not a valid checked resume. Template geometry policy and MD settings should also be identical between the two groups.

The switch and its interface tests do not establish predictive accuracy or correct staple geometry. This release does not report a newly executed GPU ablation experiment.
