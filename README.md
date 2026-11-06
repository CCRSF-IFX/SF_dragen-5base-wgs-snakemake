# DRAGEN 5-base WGS Snakemake pipeline


```bash
run_snakemake_dragen.py /path/to/Unaligned/PROJECT 8 hg38 2 poolv45 staging01
```


Human paired-end WGS with Illumina 5-base methylation preparation, hg38, and DRAGEN **4.5.4**. This is the WGS/gDNA pipeline; the separate cfDNA repository is [SF_dragen-5base-cfdna-snakemake](https://github.com/CCRSF-IFX/SF_dragen-5base-cfdna-snakemake).


## Status


The pipeline supports per-pair/per-sample DRAGEN jobs and the `poolv45` node pool, allowing up to four appliance jobs concurrently on dn005, dn006, dn007, and dn008. Each job requests one exclusive node. Actual concurrency depends on node availability and account/QoS limits.


The original sequential production source is preserved at tag `baseline-sequential-20261028` (commit `2c213e3`). See [parallelization details](docs/PARALLELIZATION.md) for scheduling, output checks, and restart behavior.


## Run on FRCE


1. Log in as `ccrsfifx` and enter a new analysis directory named `Analysis/RUN/PROJECT`. It must be empty or contain only regular `contrast.csv` and/or `reference_overrides.csv` input files.
2. For paired somatic analysis, create a headerless `contrast.csv` with tumor, normal, and optional FFPE `yes`/`no` columns. For example: `TUMOR_01,NORMAL_01,no`. Omit the file for germline analysis.
3. Run the command above against one project directory or a quoted comma-separated list of matching flowcell project directories. Every R1/R2 pair is retained as a read group. Supported selections: `poolv45` (four-node pool), `dn005v45`, `dn006v45`, `dn007v45`, `dn008v45`, and `dn100v45` (individual selections run one appliance job at a time). `staging01` uses `/staging/test`; `staging02` uses the analysis directory.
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

## Validated QC sampling and DRAGEN resources (2026-11-02)

The 5-base WGS workflow replaces BBTools BAM sampling with samtools 1.22.1. It retains the downstream BAM/paired-FASTQ filenames, uses seed 0, and samples QNAME groups toward approximately 5,000,000 alignment records (not read pairs). Smaller inputs are copied without subsampling. Sampling adds no mapped, proper-pair, duplicate, or QC flag filters.

Standard name collation and paired FASTQ conversion validate matching names/counts, FASTQ structure, and sequence/quality lengths before publishing paired outputs. Secondary/supplementary records, category-0 reads, and singletons retain the documented FASTQ conversion treatment. Validation JSON and the sampling completion marker are declared workflow outputs; FastQScreen, Kraken and Krona keep their existing inputs.

Deploy `samtools_qc.py` beside the 5-base templates. `program.py` references that shared helper, and setup validates its presence. The site runtime is Python 3.7.1/Snakemake 5.8.1, with samtools 1.22.1 for these QC steps. Both setup entrypoints cap sampling at four simultaneous jobs through `sampling_slots=4`.

Only the five DRAGEN appliance rules receive exclusive allocations with `mem=0`, requesting all Slurm-schedulable node memory. Non-appliance memory settings and the existing DRAGEN node selection/concurrency limits remain unchanged. Appliance hostname checks normalize operating-system hostnames to configured Slurm node identifiers.

Nine validation checks passed, including synthetic reproducible/template-consistent sampling, exact small-input copying, flag retention, paired FASTQ and negative controls, helper/allocation guards, resource-policy checks, and complete isolated mixed-cohort and germline Snakemake dry-runs. These validate code and command generation, not a new end-to-end production analysis.

## Multi-flowcell 5-base input (2026-11-02)

Option 8 accepts a quoted comma-separated list of flowcell project directories:

```bash
run_snakemake_dragen.py '/path/to/RUN_A/Unaligned/PROJECT,/path/to/RUN_B/Unaligned/PROJECT' 8 hg38 2 poolv45 staging01
```

Run setup in a new analysis directory. The prepare-only helper accepts the same input string. Project names and sample sets must match, with consistent project-scoped LIMS identity, indexes, assay and reference metadata. Duplicate directories or physical FASTQs, missing mates and ambiguous naming are rejected. Boundary whitespace is normalized; directory order produces the same manifest.

Every flowcell/lane/chunk retains a separate deterministic RGID and its biological sample RGSM in `fastq_list.csv`. DRAGEN selects all read groups for that sample. `input_manifest.json` records source and metadata provenance; the Snakefile derives its samples from `fastq_list.csv` and declares every source FASTQ as an input. Single-flowcell operation and existing one-pair symlink names remain supported.

For a confirmed reference-label error, an optional project-local `reference_overrides.csv` uses the exact columns `Sample_Name,Reference_Genome,Reason`, with an explicitly confirmed sample, `hg38` and a nonempty reason. Original metadata and the effective reference remain recorded separately. This mechanism cannot override sample, project, library or index identity, and setup does not edit shared run metadata.

Validation passed 30 checks and four isolated dry-runs covering multi-flowcell mixed/germline input, single-flowcell compatibility and explicit reference overrides, plus a deployed-wrapper setup ending with answer `n`. DRAGEN 4.5.4, methylation masking, samtools QC and appliance resource policies are retained. These checks establish setup and DAG behavior; they do not claim a completed production analysis.

## Methylation statistics and delivery
The final DRAGEN Excel report includes MethylMetrics (combined sample summaries) and MethylQC (lambda and pUC19 controls), including merged-flowcell inputs. Context percentages use DRAGEN's sample-wide summaries, not per-read-group averages. The 5-base packager includes native cytosine reports, M-bias outputs, and methylation metrics in methylation_calling.tar with DME metadata and checksum/registration handling.
See [methylation reporting and delivery](docs/METHYLATION_REPORTING.md) for formats, validation, and deployment. Preparation with --skipDME creates scripts and metadata only; archive creation and uploads run through Slurm on compute nodes.
