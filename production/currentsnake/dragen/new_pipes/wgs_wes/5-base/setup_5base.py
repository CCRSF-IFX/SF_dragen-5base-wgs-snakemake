#!/usr/bin/env python3
"""Conservative setup-only entrypoint for hg38 paired WGS plus 5-base calls."""

from __future__ import annotations

import argparse
import ast
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple


LAUNCHER = Path("/mnt/ccrsf-ifx/Software/scripts/bin/run_snakemake_dragen.py")
SNAKEMAKE = Path("/mnt/nasapps/development/python/3.7.1/bin/snakemake")
PRODUCTION_5BASE = Path(
    "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/new_pipes/wgs_wes/5-base"
)
CORE_TEMPLATES = ("Snakefile", "reference.py", "program.py")
KNOWN_HELPERS = {
    "samtools_qc": "samtools_qc.py",
    "report_5base": "run_report_dragen_5base.py",
    "meta2json_5base": "run_meta2json_dragen_5base.py",
}
NODE_CONFIG = {
    "dn005v45": ("dn005", "dragen"),
    "dn006v45": ("dn006", "dragen"),
    "dn007v45": ("dn007", "dragen"),
    "dn008v45": ("dn008", "dragen"),
    "dn100v45": ("dn100", "nci-dragen"),
    "poolv45": ("poolv45", "dragen"),
}
FASTQ_RE = re.compile(r"^(?P<stem>.+)_R(?P<read>[12])_001\.fastq\.gz$")
VERSION_RE = re.compile(r"(?<!\d)4[._-]5[._-]4(?!\d)")
RULE_RE = re.compile(r"(?m)^\s*rule\s+([A-Za-z_][A-Za-z0-9_]*)\s*:")


class SetupError(RuntimeError):
    pass


@contextmanager
def working_directory(path: Path):
    old = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def resolved(path: Path) -> Path:
    return path.expanduser().resolve(strict=False)


def resolve_arguments(args: argparse.Namespace) -> Tuple[Path, Path, Optional[Path]]:
    raw_analysis = args.analysis.expanduser()
    if raw_analysis.is_symlink():
        raise SetupError("analysis path must not be a symlink")
    return (
        resolved(args.unaligned),
        raw_analysis.resolve(strict=False),
        resolved(args.contrast) if args.contrast else None,
    )


def is_within(path: Path, parent: Path) -> bool:
    try:
        path.relative_to(parent)
        return True
    except ValueError:
        return False


def check_analysis_target(analysis: Path, unaligned: Path) -> None:
    production = PRODUCTION_5BASE.resolve()
    if is_within(analysis, unaligned) or is_within(unaligned, analysis):
        raise SetupError("analysis and unaligned directories must not contain one another")
    if is_within(analysis, production):
        raise SetupError("analysis directory must not be the production template directory or its child")
    if analysis.is_symlink():
        raise SetupError("analysis path must not be a symlink")
    if analysis.exists():
        if not analysis.is_dir() or analysis.is_symlink():
            raise SetupError("analysis path must be a real directory")
        entries = list(analysis.iterdir())
        bad = [p.name for p in entries if p.name != "contrast.csv" or not p.is_file() or p.is_symlink()]
        if bad:
            raise SetupError(
                "existing analysis directory may contain only a regular contrast.csv; found: "
                + ", ".join(sorted(bad))
            )
    elif not analysis.parent.is_dir():
        raise SetupError("analysis parent directory does not exist")


def discover_fastqs(unaligned: Path) -> Dict[str, Tuple[Path, Path]]:
    if not unaligned.is_dir() or unaligned.is_symlink():
        raise SetupError("unaligned must be one accessible, real directory")
    grouped: Dict[str, Dict[str, List[Path]]] = {}
    locations: List[Tuple[str, Iterable[Path]]] = [("", unaligned.glob("*_R?_001.fastq.gz"))]
    locations.extend((d.name[7:], d.glob("*_R?_001.fastq.gz")) for d in unaligned.glob("Sample_*") if d.is_dir())
    for directory_sample, paths in locations:
        for path in paths:
            match = FASTQ_RE.match(path.name)
            if not match:
                continue
            sample = directory_sample or match.group("stem")
            if not sample or any(c in sample for c in ",/\n\r"):
                raise SetupError(f"unsafe sample name derived from {path}")
            if not path.is_file() or not os.access(path, os.R_OK) or path.stat().st_size <= 0:
                raise SetupError(f"FASTQ is inaccessible or empty: {path}")
            grouped.setdefault(sample, {"1": [], "2": []})[match.group("read")].append(path.resolve())
    if not grouped:
        raise SetupError("no paired *_R[12]_001.fastq.gz files found")
    pairs: Dict[str, Tuple[Path, Path]] = {}
    for sample, reads in sorted(grouped.items()):
        if len(reads["1"]) != 1 or len(reads["2"]) != 1:
            raise SetupError(
                f"sample {sample!r} must have exactly one R1 and one R2; "
                f"found R1={len(reads['1'])}, R2={len(reads['2'])} (multi-lane input is rejected)"
            )
        r1_stem = FASTQ_RE.match(reads["1"][0].name).group("stem")
        r2_stem = FASTQ_RE.match(reads["2"][0].name).group("stem")
        if r1_stem != r2_stem:
            raise SetupError(f"sample {sample!r} has mismatched R1/R2 filename stems")
        pairs[sample] = (reads["1"][0], reads["2"][0])
    return pairs


def contrast_samples(path: Path) -> List[str]:
    if not path.is_file() or path.is_symlink():
        raise SetupError(f"contrast must be a regular file: {path}")
    found: List[str] = []
    with path.open(newline="") as handle:
        for line_no, row in enumerate(csv.reader(handle), 1):
            if not row or all(not cell.strip() for cell in row):
                continue
            if len(row) < 2:
                raise SetupError(f"contrast row {line_no} has fewer than two columns")
            if any(cell != cell.strip() for cell in row):
                raise SetupError(f"contrast row {line_no} contains leading or trailing whitespace")
            found.extend(cell for cell in row[:2] if cell)
    if not found:
        raise SetupError("contrast contains no sample names")
    return found


def validate_contrast(path: Optional[Path], samples: Iterable[str]) -> None:
    if path is None:
        return
    unknown = sorted(set(contrast_samples(path)) - set(samples))
    if unknown:
        raise SetupError("contrast references samples absent from FASTQs: " + ", ".join(unknown))


def validate_node(node_key: str) -> Tuple[str, str]:
    if node_key not in NODE_CONFIG:
        raise SetupError("unsupported 4.5.4 node key: " + node_key)
    return NODE_CONFIG[node_key]


def load_launcher():
    spec = importlib.util.spec_from_file_location("ccrsf_dragen_launcher", LAUNCHER)
    if spec is None or spec.loader is None:
        raise SetupError(f"cannot import launcher: {LAUNCHER}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for name in ("prepare_dragen_environment", "create_fastq_links", "create_config_file"):
        if not callable(getattr(module, name, None)):
            raise SetupError(f"launcher lacks required function {name}")
    return module


def helper_assignments(program_text: str) -> Dict[str, str]:
    try:
        tree = ast.parse(program_text)
    except SyntaxError as exc:
        raise SetupError(f"program.py is not valid Python: {exc}") from exc
    values: Dict[str, str] = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in KNOWN_HELPERS and isinstance(node.value, ast.Str):
                values[name] = node.value.s
    return values


def _string_value(node: ast.AST) -> Optional[str]:
    if isinstance(node, ast.Str):
        return node.s
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    return None


def _exact_config_test(node: ast.AST, attribute: str, value: str) -> bool:
    return (
        isinstance(node, ast.Compare)
        and len(node.ops) == 1
        and isinstance(node.ops[0], ast.Eq)
        and len(node.comparators) == 1
        and isinstance(node.left, ast.Attribute)
        and isinstance(node.left.value, ast.Name)
        and node.left.value.id == "config"
        and node.left.attr == attribute
        and _string_value(node.comparators[0]) == value
    )


def hg38_454_reference(reference_text: str) -> str:
    try:
        tree = ast.parse(reference_text)
    except SyntaxError as exc:
        raise SetupError(f"reference.py is not valid Python: {exc}") from exc
    for node in tree.body:
        if not isinstance(node, ast.If) or not _exact_config_test(node.test, "ref", "hg38"):
            continue
        for version_if in ast.walk(node):
            if not isinstance(version_if, ast.If):
                continue
            if _exact_config_test(version_if.test, "version", "dragen-4.5.4"):
                for statement in version_if.body:
                    if (
                        isinstance(statement, ast.Assign)
                        and any(isinstance(target, ast.Name) and target.id == "ref1" for target in statement.targets)
                    ):
                        return _string_value(statement.value) or ""
                return ""
    return ""


def template_names(base: Path) -> Tuple[str, ...]:
    """Return core templates plus only helpers referenced by a safe relative name."""
    program_path = base / "program.py"
    if not program_path.is_file():
        return CORE_TEMPLATES
    extras: List[str] = []
    for variable, expected in KNOWN_HELPERS.items():
        value = helper_assignments(program_path.read_text()).get(variable)
        if value and not Path(value).is_absolute():
            if Path(value).name != expected or len(Path(value).parts) != 1:
                raise SetupError(f"{variable} must use the approved helper filename {expected}")
            extras.append(expected)
    return CORE_TEMPLATES + tuple(extras)


def validate_templates(base: Path, helper_base: Optional[Path] = None) -> None:
    missing = [name for name in CORE_TEMPLATES if not (base / name).is_file()]
    if missing:
        raise SetupError("missing local 5-base template(s): " + ", ".join(missing))
    snake = (base / "Snakefile").read_text()
    reference = (base / "reference.py").read_text()
    program = (base / "program.py").read_text()
    rules = set(RULE_RE.findall(snake))
    required_rules = {"dragen_somatic", "dragen_tumor_only", "dragen_germ", "dragen_pair_germ", "dragen_joint"}
    unsupported_rules = {"dragen_methylation", "dragen_map", "dragen_sv", "dragen_sv_tumor_only", "dragen_sv_germ"}
    if required_rules - rules:
        raise SetupError("Snakefile lacks required active rule(s): " + ", ".join(sorted(required_rules - rules)))
    if rules & unsupported_rules:
        raise SetupError("Snakefile defines unsupported standalone rule(s): " + ", ".join(sorted(rules & unsupported_rules)))
    active_snake = "\n".join(line for line in snake.splitlines() if not line.lstrip().startswith("#"))
    binary = re.search(r'return\s+["\']/opt/dragen/4\.5\.4/bin/dragen\s*["\']', active_snake)
    if (
        not binary
        or '--methylation-conversion illumina' not in active_snake
        or '--methylation-generate-cytosine-report true' not in active_snake
    ):
        raise SetupError("Snakefile does not prove the DRAGEN 4.5.4 binary and enabled methylation conversion")
    ref_value = hg38_454_reference(reference)
    if not all(token in ref_value for token in ("/hg38_v45/", ".graph.", ".methyl_cg.")) or "methylated_combined" in ref_value:
        raise SetupError("reference.py 4.5.4 ref1 must be the hg38 v45 non-combined graph methyl_cg hash")
    assignments = helper_assignments(program)
    for variable, expected in KNOWN_HELPERS.items():
        value = assignments.get(variable)
        if not value or Path(value).name != expected:
            raise SetupError(f"program.py must define {variable} with approved helper {expected}")
        source = (helper_base or base) / expected if Path(value).is_absolute() else base / expected
        if not source.is_file() or source.is_symlink():
            raise SetupError(f"referenced 5-base helper is missing or not a regular local file: {expected}")
        if Path(value).is_absolute() and Path(value).parent != PRODUCTION_5BASE:
            raise SetupError(f"{variable} absolute path must be under {PRODUCTION_5BASE}")
    extra_missing = [name for name in template_names(base) if not (base / name).is_file()]
    if extra_missing:
        raise SetupError("missing local 5-base template(s): " + ", ".join(extra_missing))


APPLIANCE_RULES = {"dragen_somatic", "dragen_tumor_only", "dragen_germ", "dragen_pair_germ", "dragen_joint"}

def cluster_route(node: str, partition: str) -> str:
    if node == "poolv45":
        # FRCE dragen currently contains dn003-dn008. The runtime host guard
        # also enforces the explicit four-node allowlist before DRAGEN starts.
        return "dragen --exclusive --exclude=dn003,dn004"
    return f"{partition} --exclusive --nodelist={node}"

def configure_submit(path: Path, node_key: str) -> None:
    limit = 4 if node_key == "poolv45" else 1
    text = path.read_text()
    if "--resources dragen_slots=" in text:
        text = re.sub(r"--resources dragen_slots=\d+", f"--resources dragen_slots={limit}", text)
    else:
        if text.count(" -j 100 ") != 1:
            raise SetupError("unexpected submit template: cannot install DRAGEN concurrency cap")
        text = text.replace(" -j 100 ", f" -j 100 --resources dragen_slots={limit} ")
    if re.search(r"(?<!\S)sampling_slots=\d+", text):
        text = re.sub(r"(?<!\S)sampling_slots=\d+", "sampling_slots=4", text)
    else:
        text = text.replace(f"--resources dragen_slots={limit}", f"--resources dragen_slots={limit} sampling_slots=4")
    path.write_text(text)

def patch_cluster(path: Path, node: str, partition: str) -> None:
    cluster = json.loads(path.read_text())
    absent = sorted(APPLIANCE_RULES - set(cluster))
    if absent:
        raise SetupError("cluster template lacks active DRAGEN rule(s): " + ", ".join(absent))
    for rule in APPLIANCE_RULES:
        cluster[rule]["partition"] = cluster_route(node, partition)
        cluster[rule]["mem"] = "0"  # All schedulable memory on the exclusive DRAGEN node.
    # Report generation and usage aggregation are CPU jobs, not appliance jobs.
    cluster["dragen_report"]["partition"] = "short"
    cluster.setdefault("dragen_usage", {}).update({"partition": "norm", "threads": "1", "mem": "4g", "time": "01:00:00"})
    cluster.setdefault("ancestry", {}).update({"partition": "norm", "mem": "16g", "time": "12:00:00", "threads": "4"})
    path.write_text(json.dumps(cluster, indent=4) + "\n")


def write_config(path: Path, unaligned: Path, analysis: Path, node_key: str = "dn008v45") -> None:
    path.write_text(
        f'unaligned={json.dumps(str(unaligned))}\nanalysis={json.dumps(str(analysis))}\n'
        'pipeline="8"\nref="hg38"\npaired="2"\nversion="dragen-4.5.4"\n'
        f'staging={json.dumps(str(analysis))}\n'
        f'dragen_node={json.dumps(node_key)}\nmax_dragen_jobs={4 if node_key == "poolv45" else 1}\n'
    )


def verify_generated(
    stage: Path,
    analysis: Path,
    pairs: Dict[str, Tuple[Path, Path]],
    node: str,
    helper_base: Path,
) -> None:
    config = (stage / "config.py").read_text()
    if not all(token in config for token in ('pipeline="8"', 'ref="hg38"', 'paired="2"', 'version="dragen-4.5.4"')):
        raise SetupError("generated config escaped the pinned route")
    if f'staging={json.dumps(str(analysis))}' not in config:
        raise SetupError("generated config does not stage in the analysis directory")
    with (stage / "cluster.json").open() as handle:
        cluster = json.load(handle)
    for rule, values in cluster.items():
        if rule in APPLIANCE_RULES and values.get("partition") != cluster_route(node, validate_node(node + "v45")[1] if node != "poolv45" else "dragen"):
            raise SetupError(f"DRAGEN cluster route is inconsistent for {rule}")
        if rule in APPLIANCE_RULES and str(values.get("mem")) != "0":
            raise SetupError(f"DRAGEN cluster memory must request the whole exclusive node for {rule}")
    with (stage / "fastq_list.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != len(pairs) or {row["RGSM"] for row in rows} != set(pairs):
        raise SetupError("generic FASTQ manifest differs from validated input")
    validate_templates(stage, helper_base=helper_base)


def install_stage(stage: Path, analysis: Path, preserve_contrast: bool) -> None:
    """Install through a held directory fd so a target-path swap cannot redirect files."""
    flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(str(analysis), flags)
    try:
        identity = os.fstat(fd)
        for item in stage.iterdir():
            current = os.lstat(str(analysis))
            if (current.st_dev, current.st_ino) != (identity.st_dev, identity.st_ino):
                raise SetupError("analysis directory changed before install")
            if item.name == "contrast.csv" and preserve_contrast:
                continue
            os.replace(str(item), item.name, dst_dir_fd=fd)
    finally:
        os.close(fd)


def setup(args: argparse.Namespace) -> None:
    unaligned, analysis, contrast = resolve_arguments(args)
    check_analysis_target(analysis, unaligned)
    pairs = discover_fastqs(unaligned)
    existing_contrast = analysis / "contrast.csv"
    if contrast and existing_contrast.exists() and contrast != existing_contrast.resolve():
        raise SetupError("use either existing analysis/contrast.csv or --contrast, not both")
    selected_contrast = contrast or (existing_contrast if existing_contrast.exists() else None)
    validate_contrast(selected_contrast, pairs)
    node, partition = validate_node(args.node)
    template_dir = Path(__file__).resolve().parent
    validate_templates(template_dir)
    launcher = load_launcher()

    with tempfile.TemporaryDirectory(prefix=".setup_5base.", dir=analysis.parent) as temp_name:
        stage = Path(temp_name)
        with working_directory(stage):
            try:
                helper_node = args.node if args.node != "poolv45" else "dn008v45"
                launcher.prepare_dragen_environment("8", "hg38", "2", args.node, "staging02")
                launcher.create_fastq_links(str(unaligned), "WGS")
                launcher.create_config_file(str(unaligned), "8", "hg38", "2", args.node, "staging02")
            except SystemExit as exc:
                raise SetupError(f"generic launcher helper failed ({exc.code})") from exc
        for name in template_names(template_dir):
            shutil.copy2(template_dir / name, stage / name)
        # Preserve the reviewed SLURM wrapper as submit.sh. This setup never executes it.
        write_config(stage / "config.py", unaligned, analysis, args.node)
        patch_cluster(stage / "cluster.json", node, partition)
        configure_submit(stage / "submit.sh", args.node)
        if selected_contrast:
            shutil.copy2(selected_contrast, stage / "contrast.csv")
        verify_generated(stage, analysis, pairs, node, template_dir)
        if not analysis.exists():
            try:
                analysis.mkdir()
            except FileExistsError as exc:
                raise SetupError("analysis path appeared or changed during setup") from exc
        install_stage(stage, analysis, selected_contrast == existing_contrast)

    env = os.environ.copy()
    env["PATH"] = str(SNAKEMAKE.parent) + os.pathsep + env.get("PATH", "")
    command = [str(SNAKEMAKE), "--dry-run", "--printshellcmds", "--nolock"]
    result = subprocess.run(command, cwd=analysis, env=env, text=True, capture_output=True, check=False)
    output = result.stdout + result.stderr
    (analysis / "dryrun_all_commands.txt").write_text(output)
    if result.returncode:
        raise SetupError(f"Snakemake dry-run failed ({result.returncode}); see {analysis / 'dryrun_all_commands.txt'}")
    print(f"Setup and dry-run succeeded: {analysis}")
    print("No jobs were submitted. A future launch of preserved submit.sh is a separate explicit action.")


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Prepare and dry-run the dedicated hg38 paired-WGS 5-base route; never submit jobs.")
    p.add_argument("unaligned", type=Path, help="single directory containing one FASTQ pair per sample")
    p.add_argument("analysis", type=Path, help="new empty directory, or directory containing only contrast.csv")
    p.add_argument("--node", choices=sorted(NODE_CONFIG), default="dn008v45", help="validated DRAGEN 4.5.4 node key")
    p.add_argument("--contrast", type=Path, help="optional external contrast.csv; omission selects germline analysis")
    return p


def main(argv: Optional[List[str]] = None) -> int:
    try:
        setup(parser().parse_args(argv))
        return 0
    except SetupError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
