# Baseline captured 2026-10-28

This is the sequential production WGS 5-base workflow, captured before four-node parallelization. The snapshot includes 14 installed source/documentation files. `SOURCE_MANIFEST.json` records original and publication SHA256 values.

Only three captured files differ: the dedicated README uses synthetic sample/project examples; the shared wrapper's help example uses a generic path; and the submit template's named notification recipient is removed. DRAGEN command construction, references, dependencies, and scheduling behavior were not changed.

Publication checks: all included Python sources compile; cluster.json parses; shell scripts pass bash syntax checks (recorded in publication evidence); scans found no real sample/project identifiers, credentials, real contrast.csv/FASTQ manifests, caches, results, or old backups. The 5-base config.py is an intentional non-runnable template guard.

Previous setup/DAG validation from 2026-10-19 covered paired somatic, tumor-only, germline, and mixed configurations. Those checks and a 155-job paired dry-run predate this capture. No new Snakemake analysis, Slurm submission, DRAGEN execution, or biological validation was performed for publication.

The separate setup README mentions tests from its original validation staging area; those historical tests are not part of this source snapshot. Do not interpret that command as an available repository test suite.

The source baseline retains inherited whitespace and legacy regular-expression escape syntax. A whole-snapshot git diff --check reports pre-existing whitespace; new repository documentation passes the check. Python 3.12 reports escape SyntaxWarnings in older helpers, while compilation succeeds. No formatting cleanup was applied to the captured runtime baseline.
