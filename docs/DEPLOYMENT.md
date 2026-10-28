# Site deployment

The `production/currentsnake/` hierarchy mirrors selected installed files under `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/`. Preserve approved production backups before a future deployment. No production files were changed during this snapshot/publication.

The wrapper at `dragen/run_snakemake_dragen.py` uses `PATHSCRIPTS=/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake`. The installed bin alias points to this wrapper. Copying or invoking the wrapper from a checkout does not make its templates checkout-relative. The dedicated setup helper also references the installed wrapper/templates. Its README describes a separate prepare-only route; option 8 is the normal launcher route.

Included shared dependencies: `cluster.json`, `submit_dragen_slurm.sh`, `cluster_status.py`, `runParametersImport`. The submit template's notification address was removed for publication; configure it before installing it. Do not replace the site's full shared launcher tree with this partial snapshot. Other wrapper pipeline choices depend on files outside this repository.

External dependencies remain installed on FRCE: Python 3.7.1 and Snakemake 5.8.1, Slurm, DRAGEN 4.5.4 and its license/appliance, the hg38 v4.5 reference bundle and annotation/noise resources, VerifyBAMID/SVD resources, tool environments in program.py, and common report/delivery helpers under `/mnt/ccrsf-ifx/Software/scripts/bin/`. These binaries, databases, proprietary tools, and reference files are not distributed here. The custom report/meta2json helpers are included but also import the site's shared Python library.

The workflow includes reporting, archival copies, metadata generation, and email hooks. Running it is more than variant calling. A dry-run or syntax check must not be represented as execution of these downstream stages.

Future parallelization should be developed after this baseline: per-pair/per-sample jobs, explicit dependencies, isolated staging directories, exclusive node allocations, and a four-appliance limit. It must be tested separately before deployment or submission.
