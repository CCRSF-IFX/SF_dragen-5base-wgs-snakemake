"""Non-runnable production template for the 5-base WGS workflow.

An approved launcher must create a project-local config.py containing the
unaligned input, analysis directory, staging directory, and fixed values
pipeline='2', ref='hg38', paired='2', version='dragen-4.5.4'.
"""

raise RuntimeError(
    "Template only: create a project-local config.py through the approved "
    "5-base launcher; no project or staging target is safe to assume."
)
