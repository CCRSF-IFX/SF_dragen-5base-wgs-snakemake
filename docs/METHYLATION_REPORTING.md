# Methylation reporting and DME delivery
## Excel integration
run_report_dragen_5base.py calls methylation_5base.add_methylation_worksheets while building the canonical *_dragen.xlsx. No separate *_methylMetrics.xlsx merge step is required.
- MethylMetrics: sample/analysis unit, native methylation group, total pairs, uniquely best aligned pairs, mapping efficiency, C observations analyzed, and methylated/unmethylated counts and methylation percent for CpG, CHG, CHH, and unknown contexts.
- MethylQC: the same metrics for native lambda and pUC19 control summaries.

Counts are C observations, not distinct genomic sites. Rates are on a 0-100 scale. Context methylation percent is methylated/(methylated+unmethylated) in that context; it is not the fraction of all cytosines. Missing optional values are NA, not zero.
Global METHYL CALLING and METHYL QC rows are used. PER RG rows are excluded to avoid double counting or averaging rates across flowcells/lanes. Read-group IDs need not equal sample names. Multiple native summary groups remain separate.
The mapping Summary sheet also reads sample-wide MAPPING/ALIGNING SUMMARY totals for standalone samples, avoiding missing totals or overwritten counts for multi-read-group inputs. Paired mapping parsing is unchanged.

## Packaging and upload
The dedicated run_meta2json_dragen_5base.py calls plan_methylation_archive and adds methylation_calling.tar to the analysis file list, along with its DME object metadata.
Native CX_report.txt[.gz] files (including controls), M-bias.txt[.gz] files, and methyl_metrics.csv files from Sample_* and Pair_* directories are selected. Cytosine-report indexes and available CG/CHG/CHH report variants are supported. BAMs, FASTQs, and variant-call archives are excluded from this additional archive.
A null-delimited, deterministic member list supports safe filenames and preserves unit-relative paths. The planner inventories filenames and never scans native cytosine reports. Missing native CX reports for metrics-producing units fail planning.
Tar writes a temporary archive and replaces the target only after success. Archive/checksum/upload commands run in the generated Slurm script; --skipDME retains preparation-only behavior. The existing MD5 rewrite, registration, and DME check chain handles the new archive. Generation is not evidence of an upload.
The canonical *_dragen.xlsx is preferred over the legacy *_methylMetrics.xlsx if both exist.
Run large tar, checksum and upload operations only on an allocated compute node, never on a login node.

## Dependencies and deployment
Install methylation_5base.py alongside both dedicated scripts in the 5-base directory; both import it directly. Deploy the updated Snakefile as well. Reporting waits for all appliance completion markers, and analysis packaging waits for final Excel/Word reports. The wrapper and unrelated pipelines need no changes for this update.

## Validation
Run synthetic regression tests with:

    python3 -m unittest discover -s tests -p test_methylation_reporting.py

Tests cover combined summaries with run-specific RG identifiers, separate controls, paired groups, missing/duplicate summaries, context-rate semantics, missing values, archive inventories/metadata, and missing CX-report failures. Tests do not run tar or upload.
An existing production cohort was independently checked locally: 27 sample rows, 54 control rows, 324 context rates, and 162 native archive members. Existing report tabs/cells/styles were preserved when adding the new tables. These counts describe that cohort, not fixed pipeline limits. No native cytosine reports were scanned and no archive/upload was started during these checks.
Production-source hashes for this update are recorded in METHYLATION_SOURCE_MANIFEST.json; earlier SOURCE_MANIFEST.json describes the original baseline.
