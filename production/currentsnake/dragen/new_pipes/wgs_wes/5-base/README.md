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

Both the main option-8 wrapper and the prepare-only helper use `setup_5base.py` to configure exclusive DRAGEN jobs with `mem=0` (all Slurm-schedulable node memory). This applies only to the five appliance rules; CPU-job memory settings remain unchanged. No project-specific retry sample, dn006 pin or 384G override is carried into these templates. Existing populated projects are not automatically updated or restarted.

## Multi-flowcell input

Option 8 accepts one project directory or a **quoted comma-separated list** of flowcell project directories:

```bash
run_snakemake_dragen.py '/path/to/RUN_A/Unaligned/PROJECT,/path/to/RUN_B/Unaligned/PROJECT' 8 hg38 2 poolv45 staging01
```

The prepare-only entrypoint accepts the same input string as its first argument. Use a new analysis directory; neither entrypoint upgrades a populated project. Multi-input project names and sample sets must match exactly. Matching run-level `_metadata.csv` exports are required for every input; sample/LIMS identity, project, indexes, application and reference must agree. Conflicting or missing metadata stops setup for review rather than silently merging or dropping samples. Single-input FASTQs without run metadata remain supported.

Each flowcell/lane/chunk contributes a separate `fastq_list.csv` row with a unique, deterministic RGID and the same biological sample RGSM. DRAGEN selects all rows for that RGSM in one sample/pair call; original FASTQs are never concatenated or overwritten by setup. Native BCL FASTQ-list sample/mate/lane information is cross-checked when present. Named native libraries are retained; otherwise the established WGS library label is preserved rather than inferred anew. The native lane field can be a logical lane for lane-merged BCL output.

`input_manifest.json` records normalized input paths, read-group provenance and project-scoped identity metadata. Input order and boundary whitespace do not alter the manifest. Duplicate directories or physical FASTQs, missing mates, conflicting prefixes, mixed split/unsplit files and unequal sample sets are rejected. Single-input one-pair-per-sample symlink names remain compatible; multiple read groups use collision-free links. The Snakefile derives samples from the manifest and declares every source FASTQ as an input, preventing a final-flowcell-only sample list or unnoticed missing input.

This change retains DRAGEN 4.5.4, hg38, paired reads, existing methylation masking, samtools QC and node-pool/resource policies. Multi-flowcell support changes input grouping, not scientific caller settings. Inspect the generated manifest and dry-run before choosing whether to submit. These checks establish metadata consistency, not an independent biological identity assay.

For an independently confirmed reference-label error, put a regular `reference_overrides.csv` in the **new** analysis directory before setup. Its exact header is `Sample_Name,Reference_Genome,Reason`; each explicitly confirmed sample needs one row with `hg38` and a nonempty reason. This file may coexist with `contrast.csv`. There is no implicit correction: the input manifest preserves original metadata, effective identities, and the override/reason. Overrides cannot change sample, library, index, or project identities. Original run metadata is never edited by setup.

## Methylation reporting and DME packaging
The canonical final *_dragen.xlsx now includes MethylMetrics (sample-wide totals and CpG/CHG/CHH/unknown-context methylation) and MethylQC (lambda and pUC19 controls). Counts are C observations, not unique genomic sites. Rates are DRAGEN's global 0-100 percentages, never averages of per-read-group percentages. The legacy summaryMethylMetrics.py is not required. Native metrics remain available in the archive.
The dedicated run_meta2json_dragen_5base.py includes methylation_calling.tar in the analysis upload list, with DME object metadata and a null-delimited member inventory. It includes native sample/control CX reports, sample/control M-bias reports, and methyl_metrics.csv from Sample_* and Pair_* directories. BAMs and FASTQs are excluded from this additional archive.
Archive creation is deferred to the generated Slurm upload script; --skipDME prepares metadata/scripts only. Run tar/checksums/uploads on allocated compute nodes. A temporary archive is renamed only after successful tar, and the existing MD5/registration/check chain handles the new archive. The canonical final Excel is preferred over legacy *_methylMetrics.xlsx.
The report waits for all appliance completion markers; analysis packaging waits for the final Excel and Word reports.
