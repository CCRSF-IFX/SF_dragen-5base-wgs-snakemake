# Dedicated 5-base setup entrypoint

`setup_5base.py` prepares and dry-runs **hg38 paired WGS with DRAGEN 4.5.4 and 5-base/methylation output**. It never submits, prompts for submission, unlocks, or runs an analysis.

Deployment target:

`/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/new_pipes/wgs_wes/5-base/setup_5base.py`

Deploy it beside the approved `Snakefile`, `reference.py`, `program.py`, `run_report_dragen_5base.py`, and `run_meta2json_dragen_5base.py`. The core templates are copied into each analysis. Helpers referenced by the production absolute paths are positively validated in the deployment directory but are not redundantly copied. A helper is copied only if a future approved `program.py` uses its exact relative filename.

## Usage

```bash
python setup_5base.py UNALIGNED_DIRECTORY ANALYSIS_DIRECTORY \
  [--node poolv45] [--contrast /path/to/contrast.csv]
```

The analysis directory must be absent/empty or contain only regular `contrast.csv` and/or `reference_overrides.csv` inputs, and it must not contain or be contained by any unaligned directory. Omit `--contrast` for germline analysis. Contrast fields with leading/trailing whitespace are rejected to match the deployed Snakefile parser exactly. Existing `fastq_list.csv` files are unsupported; the manifest is generated after validating every readable, nonempty R1/R2 pair and the required metadata. Flowcells, lanes and chunks retain separate read-group rows.

Allowed node keys are `poolv45` (dn005-dn008, up to four jobs), `dn005v45`, `dn006v45`, `dn007v45`, `dn008v45`, and `dn100v45`. Node selection is validated against this explicit allowlist; Slurm `ActiveFeatures` is scheduling state, not an inventory of installed binaries, and is not used for version gating. The reviewed `Snakefile` explicitly selects `/opt/dragen/4.5.4/bin/dragen`.

On success, the analysis directory contains the templates, pinned `config.py`, validated FASTQ links/manifest, normalized `cluster.json`, preserved reviewed `submit.sh`, and `dryrun_all_commands.txt`. The setup action stops there. Any future launch of `submit.sh` is a separate, explicit supervisor-approved action.

## Local validation

```bash
python -m py_compile setup_5base.py
python setup_5base.py --help
python -m unittest discover -s /path/to/checkout/tests -p "test_*.py" -v
```

The runtime guard tests mock scientific execution. The separate checkout tests/validate_parallel.py performs genuine Snakemake dry-runs and DAG checks in isolated fixtures; it never submits or runs analysis. Run that integration driver with the site Python 3.7.1 and a new writable validation directory. The helper generates native pipeline=8 configuration and a capped submit script.

## Runtime QC helper and scheduling

Deploy `samtools_qc.py` alongside these templates. `program.py` references its production absolute path, validated through `KNOWN_HELPERS`. New setup scripts include `sampling_slots=4` alongside the existing DRAGEN slot limit. Appliance cluster entries request `mem=0` on exclusive allocations; non-appliance memory values are unchanged. The setup entrypoint remains prepare-only and does not submit an analysis.

## Preparing multiple flowcells

Option 8 accepts one project directory or a **quoted comma-separated list** of flowcell project directories:

```bash
run_snakemake_dragen.py '/path/to/RUN_A/Unaligned/PROJECT,/path/to/RUN_B/Unaligned/PROJECT' 8 hg38 2 poolv45 staging01
```

The prepare-only entrypoint accepts the same input string as its first argument. Use a new analysis directory; neither entrypoint upgrades a populated project. Multi-input project names and sample sets must match exactly. Matching run-level `_metadata.csv` exports are required for every input; sample/LIMS identity, project, indexes, application and reference must agree. Conflicting or missing metadata stops setup for review rather than silently merging or dropping samples. Single-input FASTQs without run metadata remain supported.

Each flowcell/lane/chunk contributes a separate `fastq_list.csv` row with a unique, deterministic RGID and the same biological sample RGSM. DRAGEN selects all rows for that RGSM in one sample/pair call; original FASTQs are never concatenated or overwritten by setup. Native BCL FASTQ-list sample/mate/lane information is cross-checked when present. Named native libraries are retained; otherwise the established WGS library label is preserved rather than inferred anew. The native lane field can be a logical lane for lane-merged BCL output.

`input_manifest.json` records normalized input paths, read-group provenance and project-scoped identity metadata. Input order and boundary whitespace do not alter the manifest. Duplicate directories or physical FASTQs, missing mates, conflicting prefixes, mixed split/unsplit files and unequal sample sets are rejected. Single-input one-pair-per-sample symlink names remain compatible; multiple read groups use collision-free links. The Snakefile derives samples from the manifest and declares every source FASTQ as an input, preventing a final-flowcell-only sample list or unnoticed missing input.

This change retains DRAGEN 4.5.4, hg38, paired reads, existing methylation masking, samtools QC and node-pool/resource policies. Multi-flowcell support changes input grouping, not scientific caller settings. Inspect the generated manifest and dry-run before choosing whether to submit. These checks establish metadata consistency, not an independent biological identity assay.

For an independently confirmed reference-label error, put a regular `reference_overrides.csv` in the **new** analysis directory before setup. Its exact header is `Sample_Name,Reference_Genome,Reason`; each explicitly confirmed sample needs one row with `hg38` and a nonempty reason. This file may coexist with `contrast.csv`. There is no implicit correction: the input manifest preserves original metadata, effective identities, and the override/reason. Overrides cannot change sample, library, index, or project identities. Original run metadata is never edited by setup.
