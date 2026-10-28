# Parallel implementation validation — 2026-10-28

Validated on FRCE as `ccrsfifx`, using Python 3.7.1 and Snakemake 5.8.1. No analysis jobs were submitted and no DRAGEN or downstream scientific/report/delivery commands were executed.

| Synthetic input | Somatic pair jobs | Tumor-only jobs | Germline-only jobs | Matched-normal germline jobs | Joint jobs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six tumor/normal pairs | 6 | 0 | 0 | 6 | 1 |
| Three tumor-only samples | 0 | 3 | 0 | 0 | 0 |
| Three germline samples | 0 | 0 | 3 | 0 | 1 |
| Mixed samples | 2 | 1 | 1 | 2 | 1 |
| Two tumors sharing one normal | 2 | 0 | 0 | 1 | 1 |

All five pooled cases and each of dn005v45/dn006v45/dn007v45/dn008v45/dn100v45 passed setup, genuine full-workflow dry-runs, and DAG checks. Dependency checks found no stage barriers between independent appliance jobs. Single-node generation had a one-job appliance resource cap; pool generation had four. CPU reporting/usage rules were not routed to appliances.

Restart fixtures showed that a pair with only a partial metrics file remains scheduled. When five pairs have their declared outputs and only the sixth is incomplete, exactly one somatic job is scheduled. Six runtime tests passed for preserved analysis options, unique intermediates, wrong-host rejection, missing outputs, failed command/invalid VCF marker suppression, and idempotent/conflicting hardlinks.

An isolated before/after launcher comparison produced identical generated files for choices 1-7. Pool selection by another pipeline is rejected before file creation. The standalone prepare-only helper passed genuine pool and dn005 dry-runs with native pipeline=8.

After source deployment, the actual installed bin alias was invoked against a fresh synthetic six-pair fixture using poolv45/staging01. It exited 0, generated a 165-job DAG, recorded the four-job resource cap and the dn005-dn008 route, reached the submit prompt, and stopped with input `n`. Existing analysis directories and their copied configuration were not changed.

Production backup: `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/backup_parallel_20261028T145233Z`. Five files were installed (wrapper, Snakefile, setup helper, and two READMEs), with old-source drift checks, backup checksum checks, and installed checksum verification. The shared submit template and cluster template were not changed; option 8 patches generated project copies.

Four actual concurrent DRAGEN analyses have not been run as part of this work. Real execution still depends on appliance software/resources, Slurm availability, and output quality. These are setup, command-construction, runtime-guard, and restart/DAG validation results.
