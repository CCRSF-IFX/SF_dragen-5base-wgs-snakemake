# Four-node DRAGEN scheduling

Use `run_snakemake_dragen.py INPUT 8 hg38 2 poolv45 staging01`. The existing individual node keys remain supported. This change is restricted to the dedicated 5-base workflow and option 8; the other wrapper pipeline templates are unchanged.

- One somatic job per contrast pair; one tumor-only or germline job per sample; one germline job per unique paired normal.
- Per-rule wildcard constraints prevent overlapping Sample_* completion rules.
- `dragen_slots=1` on each of the five appliance rules; generated submit.sh has `--resources dragen_slots=4` for poolv45 and `=1` for individual keys. This cap is per workflow; Slurm exclusive allocation protects appliances across workflows/users.
- Current FRCE partition `dragen` contains dn003-dn008. Pool jobs use `--partition=dragen --exclude=dn003,dn004 --exclusive --nodes=1`. A runtime hostname allowlist additionally refuses any other node. This avoids interpreting a multi-host --nodelist as an all-or-any-node request across differing Slurm versions.
- On 2026-10-28, the four nodes have 48+64+64+64=240 CPUs, within the observed dragen QoS per-user CPU limit of 256. Other jobs, QoS/account settings, and node availability can still delay execution. No Slurm ActiveFeatures version gate is used.
- Each job has its own intermediate directory under configured staging, separated by project/rule/unit/allocation. Shared source FASTQs and the manifest are read-only during execution. There is no shared sequential DRAGEN tracking-log writer.
- Per-sample BAM links use the first contrast pair deterministically. Recreating a missing marker is idempotent for matching hardlinks, while a conflicting destination is rejected.
- Matched-normal germline jobs wait for their own linked BAMs rather than all pairs. Joint genotyping consumes the declared normal gVCFs. Usage aggregation explicitly waits for every appliance completion.
- Real outputs are declared alongside completion markers. A failed exit, missing/empty required output, invalid compressed VCF header, or BAM quickcheck failure prevents successful marking. These checks do not substitute for downstream biological QC.

No variant-calling flags, trimming, reference selection, methylation-aware VerifyBAMID settings, or tool exclusions were intentionally changed. The standalone setup helper now generates pipeline=8 consistently with the wrapper.

## Verification

`tests/validate_parallel.py NEW_DIRECTORY` creates synthetic FASTQs in isolated fixture directories, generates setup via the candidate wrapper, and invokes genuine Snakemake 5.8.1 dry-runs and DAG generation. It covers six-pair, tumor-only, germline, mixed, shared-normal, and all five individual-node configurations. It checks per-unit job counts, removal of stage barriers, routing/resource limits, and incomplete/restart selection. Six runtime unit tests verify failed-command/invalid-output marker protection, staging separation, hostname rejection, preserved command flags, and hardlink restart/conflict handling.

The integration tests refer to an existing run identifier solely to obtain read-only site RunInfo metadata; no real sample data are used. Tests do not submit Slurm jobs, run DRAGEN, or execute report/email/delivery hooks. Four simultaneous appliance executions remain untested until an explicitly authorized production run.

The initial source manifest and BASELINE.md document the immutable sequential baseline. They are historical provenance, not checksums of the modified parallel source. Source deployment records contain the new installed hashes.
