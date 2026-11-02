# DRAGEN 5-base gDNA: quick start

```bash
run_snakemake_dragen.py /absolute/path/to/Unaligned/PROJECT 8 hg38 2 poolv45 staging01
```

Run as `ccrsfifx` from the project's analysis directory. This route uses paired-end human WGS, the 5-base templates, and DRAGEN **4.5.4**.

## 1. Prepare the analysis directory

Use the matching project name under `Analysis/RUN/PROJECT`. For a new setup, the directory must be empty or contain only `contrast.csv`; keep it separate from the unaligned input.

For paired somatic analysis, create a headerless `contrast.csv` before setup, with one tumor/normal pair per line:

```csv
TUMOR_01,NORMAL_01,no
```

Columns are tumor sample, normal sample, and optional FFPE flag (`yes`/`no`). Names must match the FASTQ sample names exactly. Omit `contrast.csv` for germline analysis. Input must contain exactly one R1/R2 FASTQ pair per sample, in `Sample_*` folders or the unaligned project root; merge lanes before setup if necessary.

## 2. Run the wrapper

Example for a new project, from its prepared analysis directory:

```bash
cd /scratch/ccrsf_scratch/scratch/Analysis/RUN/PROJECT

run_snakemake_dragen.py \
  /scratch/ccrsf_scratch/scratch/Illumina_Demultiplex/NovaSeq/RUN/Unaligned/PROJECT \
  8 hg38 2 poolv45 staging01
```

Arguments after the input path:

| Argument | Setting |
| --- | --- |
| Pipeline | `8` = 5-base gDNA |
| Reference | `hg38` |
| Read layout | `2` = paired-end |
| Node/version | `poolv45` = up to four jobs on dn005-dn008; or individually: `dn005v45`, `dn006v45`, `dn007v45`, `dn008v45`, or `dn100v45` |
| Staging | `staging01` = `/staging/test`; `staging02` = analysis directory |

The wrapper copies `Snakefile`, `reference.py`, and `program.py`; creates FASTQ links, `fastq_list.csv`, `config.py`, `cluster.json`, and `submit.sh`; and performs dry-runs.

## 3. Review and submit

Check the printed `config.py`, `cluster.json`, `submit.sh` (including notification address), and `dryrun_all_commands.txt`. At `Submit now? (y/n)`, enter `n` to stop after setup, or `y` to submit. Monitor with `squeue -u "$USER"` and the project's `snakemake.log`.

For an already configured project, use `run_snakemake_dragen.py --rerun` from that directory to dry-run and reach the submission prompt. Use this only when no workflow is active; it unlocks the directory. The six-argument setup command rejects an existing populated analysis directory.

If a dry-run fails, read the end of `dryrun_all_commands.txt` or the displayed error. A `ProtectedOutputException` can come from old reports or a `*_copy.txt` marker in the parent run directory that the running account cannot overwrite. Preserve conflicting old files in a dated backup and resolve permissions before retrying.

## 5-base settings

- hg38 reference: `/mnt/ccrsf-ifx/RefGenomes/DRAGEN_REF/human/hg38_v45/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1`.
- VerifyBAMID: `/mnt/ccrsf-ifx/Software/tools/verifybamid/2.0.4/VerifyBamID`, with `--Methylation` on the full BAM.
- Conpair, DNA-damage estimation, Sequenza, and SigProfiler are excluded; Somalier remains for sample identity checks.

Production templates: `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/new_pipes/wgs_wes/5-base`. The separate prepare-only helper is documented in [README_SETUP.md](README_SETUP.md).

## Parallel execution

`poolv45` schedules each tumor/normal pair or sample as a separate Slurm job. A global `dragen_slots=4` resource cap and exclusive node allocations allow at most four appliance jobs at once. The pool uses partition `dragen`, excludes dn003/dn004, and checks the allocated hostname against dn005-dn008 before invoking DRAGEN. Individual node keys retain a one-appliance-job cap. Reports and usage aggregation run on CPU partitions.

Jobs use separate staging subdirectories by project, rule, unit, and Slurm job ID. A matched normal shared by multiple pairs is linked from the first pair listed in contrast.csv and germline-called once. Joint genotyping waits for all normal gVCFs; usage aggregation waits for all appliance completions.

Completion requires a successful command plus nonempty declared VCF/index, metrics, and applicable BAM/gVCF outputs. VCF headers and BAM quickchecks are checked before an atomic completion marker is written. A metrics file alone cannot skip an incomplete job. Existing completed pairs can be reused when their declared outputs are present and up to date.

For existing projects, their copied Snakefile/config/cluster/submit files are not automatically upgraded by changing production templates. Do not run setup over a populated project. Migrate only an inactive project after reviewing its outputs and backing up its runtime files; this deployment does not modify existing project directories.

## Samtools QC sampling and memory policy

The legacy `bbtools` rule now runs the shared `samtools_qc.py` helper with samtools 1.22.1; BBTools is not executed. The approximate target is 5,000,000 alignment records, not read pairs, using explicit seed 0 and QNAME-consistent sampling. No mapped/proper-pair/duplicate/QC filters are added during sampling. Small inputs are copied without sampling.

Standard name collation and paired FASTQ conversion retain the existing category-0/singleton discard behavior and exclude secondary/supplementary records during FASTQ conversion. Paired names, counts, FASTQ structure and sequence/quality lengths are validated before outputs are published. Validation JSON and sampling completion files are declared workflow outputs. Existing downstream BAM/FASTQ names and FastQScreen/Kraken/Krona dependencies remain compatible. Sampling is capped at four concurrent jobs by `sampling_slots=4`.

Both the main option-8 wrapper and the prepare-only helper use `setup_5base.py` to configure exclusive DRAGEN jobs with `mem=0` (all Slurm-schedulable node memory). This applies only to the five appliance rules; CPU-job memory settings remain unchanged. Existing populated projects are not automatically updated or restarted.
