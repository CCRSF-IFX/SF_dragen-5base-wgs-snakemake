# DRAGEN 5-base WGS Snakemake pipeline

```bash
run_snakemake_dragen.py /path/to/Unaligned/PROJECT 8 hg38 2 poolv45 staging01
```

Human paired-end WGS with Illumina 5-base methylation preparation, hg38, and DRAGEN **4.5.4**. This is the WGS/gDNA pipeline; the separate cfDNA repository is [SF_dragen-5base-cfdna-snakemake](https://github.com/CCRSF-IFX/SF_dragen-5base-cfdna-snakemake).

## Status

The pipeline supports per-pair/per-sample DRAGEN jobs and the `poolv45` node pool, allowing up to four appliance jobs concurrently on dn005, dn006, dn007, and dn008. Each job requests one exclusive node. Actual concurrency depends on node availability and account/QoS limits.

The original sequential production source is preserved at tag `baseline-sequential-20261028` (commit `2c213e3`). See [parallelization details](docs/PARALLELIZATION.md) for scheduling, output checks, and restart behavior.

## Run on FRCE

1. Log in as `ccrsfifx` and enter a new analysis directory named `Analysis/RUN/PROJECT`. It must be empty or contain only a regular `contrast.csv`.
2. For paired somatic analysis, create a headerless `contrast.csv` with tumor, normal, and optional FFPE `yes`/`no` columns. For example: `TUMOR_01,NORMAL_01,no`. Omit the file for germline analysis.
3. Run the command above against one demultiplexed project containing one R1/R2 pair per sample. Supported selections: `poolv45` (four-node pool), `dn005v45`, `dn006v45`, `dn007v45`, `dn008v45`, and `dn100v45` (individual selections run one appliance job at a time). `staging01` uses `/staging/test`; `staging02` uses the analysis directory.
4. Review `config.py`, `cluster.json`, `submit.sh`, and `dryrun_all_commands.txt`. Enter `n` at the submission prompt to stop after setup or `y` to submit.

The setup copies the dedicated 5-base Snakefile/reference/program templates and generates project configuration and FASTQ links. For an already configured, inactive project, `run_snakemake_dragen.py --rerun` dry-runs and prompts for submission. It unlocks the directory; do not use it while a workflow is active.

## Assay settings

- BCL Convert must apply the appropriate 5-base cycle/adapter settings; retain UMI information associated with each read. A 151-cycle example uses `U7N1Y143;I10;I10;U7N1Y143` and `TrimUMI=1`; the UMI cycles are not retained as genomic sequence.
- WGS uses ordinary duplicate marking rather than UMI collapsing.
- The DRAGEN command uses `--methylation-conversion illumina`, the hg38 v4.5 `methyl_cg` reference, cytosine reporting, and the existing 10-base trimming at both ends of both reads.
- VerifyBAMID uses the site deployment `2.0.4/VerifyBamID` with `--Methylation` on the full BAM. The deployment directory name is not a claim about upstream version provenance.
- Conpair, DNA-damage estimation, Sequenza, and SigProfiler are excluded. Somalier remains for identity checks.

## Repository layout

- [Quick start](production/currentsnake/dragen/new_pipes/wgs_wes/5-base/README.md)
- [Wrapper](production/currentsnake/dragen/run_snakemake_dragen.py)
- [Snakefile and dedicated templates](production/currentsnake/dragen/new_pipes/wgs_wes/5-base/)
- Shared launcher assets under `production/currentsnake/`: `cluster.json`, `submit_dragen_slurm.sh`, `cluster_status.py`, and `runParametersImport`.
- [Deployment and external dependencies](docs/DEPLOYMENT.md)
- [Baseline provenance and verification](docs/BASELINE.md)
- [Synthetic contrast example](examples/contrast.example.csv)

## Deployment and limits

This is a site-specific source snapshot, not a portable installer. The wrapper still resolves the production `/mnt/ccrsf-ifx/.../currentsnake` paths; cloning this repository alone does not redirect the live wrapper to the clone. See deployment notes before installation. Wrapper options 1-7 are preserved for context, but their unrelated pipeline templates are not bundled here.

The published sources contain no real sample manifests, sequencing data, reference databases, analysis outputs, credentials, or old production backups. Site software/reference paths remain to document the current runtime. The README examples are synthetic, the wrapper help example is generic, and the submit template requires a local notification address.

Earlier isolated setup/DAG checks passed for paired somatic, tumor-only, germline, and mixed configurations, including a 155-job paired fixture. Publication checks do not establish complete biological validation or current production-run completion.
