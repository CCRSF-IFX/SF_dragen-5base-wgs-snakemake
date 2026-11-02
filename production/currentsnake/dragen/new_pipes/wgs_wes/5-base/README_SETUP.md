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

The analysis directory must be absent/empty or contain only a regular `contrast.csv`, and it must not contain or be contained by the unaligned directory. Omit `--contrast` for germline analysis. Contrast fields with leading/trailing whitespace are rejected to match the deployed Snakefile parser exactly. Existing `fastq_list.csv` files are unsupported; the manifest is regenerated only after validating exactly one readable, nonempty R1/R2 pair per sample. Multi-lane inputs are rejected.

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
