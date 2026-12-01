# Input contract and reference provenance

This is the historical v0.1.0 generator contract, with current launcher names.
For the unified workflow, use [the root input guide](../../../docs/INPUTS.md).
The [naming migration](../../../docs/NAMING_MIGRATION.md) does not validate new
model predictions or broaden this generator's scientific input limits.

`scripts/round2_guidance/features.py WORK` reads input.json and reference.json.
It imports installed AF3 and adjacent token_mapping.py. Do not run Python with -O:
the original generator uses assertions for its technical checks.

## input.json

Preserve MSA, templates, userCCD, residue chemistry and bond definitions.
Seeds must be [1,2,3,4,5,6]. Protein chain A is the first and guided peptide chain.
Its first template must have the full-length identity query-to-template mapping.
Keep all bondedAtomPairs including disulfides. extraCovalentAtomPairs contains
exactly one crosslink matching reference.json. userCCD provides nonstandard
residue definitions. Preserve E/Z when applicable; this single-bond example
does not validate E/Z cases. These restrictions belong to this generator, not AF3 generally.

## reference.json

| Field | Meaning |
| --- | --- |
| case.id, case.length | Case label and peptide length |
| case.endpoints | Two records: 1-based position, atom, residue |
| case.bond_order, case.EZ | Crosslink chemistry |
| atoms | Reference atom resi, name, element, xyz in angstroms |
| names | Ordered CCD names of first chain |
| residue_names | Chain ID to ordered CCD names |
| crosslink | Exact extraCovalentAtomPairs record |
| bondedAtomPairs | Exact input connection list |

Heavy reference atoms map to chain A token/atom slots. The generator uses backbone
anchors between endpoints, repeats endpoint anchors six times, and targets endpoint
side-chain coordinates (endpoint atoms weighted 2). Input/reference atoms must match.
Never change the sequence while reusing old reference coordinates or guidance NPZ.

Record reference accession/source, model/chain, residue mapping and preprocessing.
Supplied runtime evidence does not establish full original reference provenance;
this remains an author documentation item. Coordinate guidance is structural input
and must be disclosed in evaluation.

## New cases

Prepare input.json and reference.json in a new WORK, meeting the above contract.
Use the installed Python with PYTHONNOUSERSITE=1 and unset PYTHONPATH/PYTHONHOME to
run `scripts/round2_guidance/features.py WORK`. Require FEATURE_INPUT_PASS and read
selected_bucket from feature_summary.json. Set STAPLEFOLD_PYTHON and run
`deployment/run_installed_inference.sh INPUT GUIDANCE NEW_OUTPUT MODELS BUCKET`.
Then run `deployment/validate_outputs.py --input INPUT --output OUTPUT --report NEW_REPORT`.

The previous `STAPLEDFOLD_PYTHON` name is accepted only as a fallback when the new
variable is unset or empty. Paths above are relative to `upstream/StapleFold-v0.1.0/`.

Unsupported seeds/chains/crosslinks need separately validated generator changes.
A generic sequence-to-reference converter is not provided. This example is a
deployment test, not evidence for all staple chemistries or a performance benchmark.
