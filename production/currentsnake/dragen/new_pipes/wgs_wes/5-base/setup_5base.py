#!/usr/bin/env python3
"""Conservative setup-only entrypoint for hg38 paired WGS plus 5-base calls."""

from __future__ import annotations

import argparse
import ast
import csv
import importlib.util
import hashlib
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


def parse_input_paths(value) -> List[Path]:
    """Canonical deterministic input order; repeated sources are an error, never double-counted."""
    values = value if isinstance(value, (list, tuple)) else str(value).split(",")
    paths = []
    for raw in values:
        raw = str(raw).strip()
        if not raw:
            raise SetupError("empty unaligned directory in comma-separated input")
        p = Path(raw).expanduser()
        if p.is_symlink():
            raise SetupError("unaligned directory must not be a symlink: " + raw)
        p = p.resolve()
        if not p.is_dir() or re.search(r"[\s,;\\\"'`$<>|&(){}]", str(p)):
            raise SetupError("unaligned directory is inaccessible or contains unsafe characters: " + raw)
        if p in paths:
            raise SetupError("duplicate unaligned directory: " + str(p))
        if any(is_within(p, x) or is_within(x, p) for x in paths):
            raise SetupError("unaligned directories must not contain one another")
        paths.append(p)
    if not paths:
        raise SetupError("at least one unaligned directory is required")
    return sorted(paths, key=str)


def resolve_arguments(args: argparse.Namespace):
    raw_analysis = args.analysis.expanduser()
    if raw_analysis.is_symlink():
        raise SetupError("analysis path must not be a symlink")
    return (parse_input_paths(args.unaligned), raw_analysis.resolve(strict=False),
            resolved(args.contrast) if args.contrast else None)


def is_within(path: Path, parent: Path) -> bool:
    try:
        path.relative_to(parent)
        return True
    except ValueError:
        return False


def check_analysis_target(analysis: Path, unaligned: Path) -> None:
    if isinstance(unaligned, (list, tuple)):
        for source in unaligned:
            check_analysis_target(analysis, source)
        return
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
        bad = [p.name for p in entries if p.name not in ("contrast.csv", "reference_overrides.csv") or not p.is_file() or p.is_symlink()]
        if bad:
            raise SetupError(
                "existing analysis directory may contain only regular contrast.csv/reference_overrides.csv inputs; found: "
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


FASTQ_COLUMNS = ("RGID", "RGSM", "RGLB", "RGPL", "Lane", "Read1File", "Read2File")
SAFE_SAMPLE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
PAIR_RE = re.compile(r"^(?P<prefix>.+?)(?:_L(?P<lane>\d{3}))?_R(?P<read>[12])_(?P<chunk>\d{3})\.fastq\.gz$")


def read_reference_overrides(source: Path) -> dict:
    if not source.exists():
        return {}
    if not source.is_file() or source.is_symlink():
        raise SetupError("reference overrides must be a regular file: " + str(source))
    overrides = {}
    with source.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != ["Sample_Name", "Reference_Genome", "Reason"]:
            raise SetupError("reference override columns must be Sample_Name,Reference_Genome,Reason")
        for row in reader:
            if None in row or any(row.get(k) is None for k in reader.fieldnames):
                raise SetupError("malformed reference override row")
            sample = row["Sample_Name"]
            if not SAFE_SAMPLE.fullmatch(sample) or sample in overrides or row["Reference_Genome"] != "hg38" or not row["Reason"].strip():
                raise SetupError("invalid or duplicate reference override: " + sample)
            overrides[sample] = {"Reference_Genome": "hg38", "Reason": row["Reason"]}
    return overrides


def input_metadata(root: Path, samples: Iterable[str], required: bool, overrides: dict) -> dict:
    """Use the run's project-scoped LIMS export, never contacts or unrelated samples."""
    source = root.parent.parent / (root.parent.parent.name + "_metadata.csv")
    if not source.is_file():
        if required:
            raise SetupError("multi-flowcell input requires run metadata: " + str(source))
        return {"source": None, "identities": {}, "effective_identities": {}}
    identities = {}
    effective = {}
    keys = ("LIMSID", "Sample_Name", "Project", "NAS", "Application", "Index1", "Index2", "Reference_Genome")
    with source.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not set(keys).issubset(reader.fieldnames or []):
            raise SetupError("run metadata lacks required sample identity columns: " + str(source))
        for row in reader:
            if row["Project"] != root.name:
                continue
            sample = row["Sample_Name"]
            identity = {k: row[k].strip() for k in keys}
            if sample in identities:
                raise SetupError("duplicate/ambiguous metadata sample: " + sample)
            if not identity["LIMSID"]:
                raise SetupError("missing LIMS identity in metadata: " + sample)
            if required and ("5base" not in re.sub(r"[^a-z0-9]", "", identity["Application"].lower()) or not identity["Index1"] or not identity["Index2"]):
                raise SetupError("missing index identity or incompatible assay in metadata: " + sample)
            reference_matches = identity["Reference_Genome"].lower() in ("human_hg38", "hg38")
            if required and not reference_matches and sample not in overrides:
                raise SetupError("reference metadata needs review for " + sample + ": " + identity["Reference_Genome"] + "; hg38 is required; supply an explicit project reference_overrides.csv only after confirmation")
            identities[sample] = identity
            effective[sample] = dict(identity)
            if reference_matches or sample in overrides:
                effective[sample]["Reference_Genome"] = "hg38"
    if set(identities) != set(samples):
        raise SetupError("metadata/FASTQ sample sets differ for " + str(root))
    if len({r["LIMSID"] for r in identities.values()}) != len(identities):
        raise SetupError("multiple sample names map to the same LIMS identity")
    return {"source": str(source), "identities": identities, "effective_identities": effective}


def native_read_groups(root: Path, read1_files: set) -> dict:
    source = root.parent / "Reports" / "fastq_list.csv"
    if not source.is_file():
        return {}
    found = {}
    with source.open(newline="") as handle:
        for row in csv.DictReader(handle):
            value = Path(row.get("Read1File", ""))
            candidates = [value] if value.is_absolute() else [root.parent.parent / value, root.parent / value, root / value, source.parent / value]
            matches = {str(p.resolve()) for p in candidates} & read1_files
            if not matches:
                continue
            if len(matches) != 1:
                raise SetupError("ambiguous native FASTQ manifest path")
            key = matches.pop()
            if key in found:
                raise SetupError("native FASTQ manifest repeats a read pair: " + key)
            mate = Path(row.get("Read2File", ""))
            mate_candidates = [mate] if mate.is_absolute() else [root.parent.parent / mate, root.parent / mate, root / mate, source.parent / mate]
            row = dict(row)
            row["mate_candidates"] = {str(p.resolve()) for p in mate_candidates}
            row["source_manifest"] = str(source)
            found[key] = row
    if set(found) != read1_files:
        raise SetupError("native FASTQ manifest does not cover every selected read pair: " + str(source))
    return found


def discover_input_plan(value, reference_overrides=None) -> dict:
    roots = parse_input_paths(value)
    reference_overrides = reference_overrides or {}
    if any(not isinstance(v, dict) or v.get("Reference_Genome") != "hg38" or not v.get("Reason", "").strip() for v in reference_overrides.values()):
        raise SetupError("reference overrides must explicitly select hg38 and include a reason")
    multi = len(roots) > 1
    if multi and len({p.name for p in roots}) != 1:
        raise SetupError("multi-flowcell project directory names must match")
    run_names = [p.parent.parent.name for p in roots]
    if multi and len(set(run_names)) != len(run_names):
        raise SetupError("duplicate flowcell/run identity among input directories")
    all_rows, metadata, source_stats = [], [], set()
    first_samples = None
    for root in roots:
        groups = {}
        sample_prefixes, lane_modes = {}, {}
        locations = [(None, root)] + [(p.name[7:], p) for p in sorted(root.glob("Sample_*")) if p.is_dir()]
        for directory_sample, directory in locations:
            for path in sorted(directory.glob("*.fastq.gz")):
                match = PAIR_RE.fullmatch(path.name)
                if not match:
                    raise SetupError("unsupported/ambiguous FASTQ filename: " + str(path))
                prefix, lane, read, chunk = (match.group(k) for k in ("prefix", "lane", "read", "chunk"))
                has_identity_metadata = (root.parent.parent / (root.parent.parent.name + "_metadata.csv")).is_file() or (root.parent / "Reports" / "fastq_list.csv").is_file()
                sample = directory_sample or (re.sub(r"_S\d+$", "", prefix) if multi or has_identity_metadata else prefix)
                if not SAFE_SAMPLE.fullmatch(sample) or "_vs_" in sample:
                    raise SetupError("unsafe or ambiguous sample name: " + sample)
                if directory_sample and prefix not in (sample, "Sample_" + sample) and re.sub(r"_S\d+$", "", prefix) not in (sample, "Sample_" + sample):
                    raise SetupError("sample directory and FASTQ filename disagree: " + str(path))
                if sample in sample_prefixes and sample_prefixes[sample] != prefix:
                    raise SetupError("sample has ambiguous FASTQ/index prefixes: " + sample)
                sample_prefixes[sample] = prefix
                if sample in lane_modes and lane_modes[sample] != bool(lane):
                    raise SetupError("sample mixes lane-split and unsplit FASTQs: " + sample)
                lane_modes[sample] = bool(lane)
                if not path.is_file() or not os.access(path, os.R_OK) or path.stat().st_size <= 0:
                    raise SetupError("FASTQ inaccessible or empty: " + str(path))
                identity = (path.stat().st_dev, path.stat().st_ino)
                if identity in source_stats:
                    raise SetupError("duplicate FASTQ path/inode, including aliases: " + str(path))
                source_stats.add(identity)
                key = (sample, prefix, lane or "1", chunk)
                if read in groups.setdefault(key, {}):
                    raise SetupError("duplicate FASTQ read identity: " + str(path))
                groups[key][read] = str(path.resolve())
        if not groups:
            raise SetupError("no paired FASTQs found in " + str(root))
        samples = {key[0] for key in groups}
        if first_samples is not None and samples != first_samples:
            raise SetupError("flowcell sample sets differ; missing=" + ",".join(sorted(first_samples - samples)) + "; extra=" + ",".join(sorted(samples - first_samples)))
        first_samples = samples
        info = input_metadata(root, samples, multi, reference_overrides)
        metadata.append(info)
        if multi and len(metadata) > 1 and info["effective_identities"] != metadata[0]["effective_identities"]:
            changed = [s for s in sorted(samples) if info["effective_identities"][s] != metadata[0]["effective_identities"][s]]
            raise SetupError("cross-flowcell sample/library metadata differ: " + ",".join(changed))
        for key, reads in groups.items():
            if set(reads) != {"1", "2"}:
                raise SetupError("missing R1/R2 mate for " + repr(key) + " in " + str(root))
        native = native_read_groups(root, {r["1"] for r in groups.values()})
        for (sample, prefix, lane, chunk), reads in sorted(groups.items()):
            original = native.get(reads["1"], {})
            if original:
                if original.get("RGSM") not in (sample, "Sample_" + sample) or reads["2"] not in original["mate_candidates"]:
                    raise SetupError("native manifest sample/mate disagrees with FASTQs: " + reads["1"])
                if not original.get("Lane", "").isdigit():
                    raise SetupError("native manifest has invalid logical lane")
                lane = original["Lane"]
            run = root.parent.parent.name
            suffix = hashlib.sha256((sample + ":" + prefix + ":" + lane + ":" + chunk).encode()).hexdigest()[:12]
            rgid = sample + "." + run + ".L" + lane + ".C" + chunk + "." + suffix
            library = original.get("RGLB", "WGS")
            if library in ("", "UnknownLibrary"):
                library = "WGS"  # Preserve the established pipeline library policy, not a new inferred library.
            all_rows.append(dict(RGID=rgid, RGSM=sample, RGLB=library, RGPL="Illumina", Lane=lane,
                                 Read1File=reads["1"], Read2File=reads["2"], source_input=str(root),
                                 source_run=run, native_RGID=original.get("RGID"),
                                 native_manifest=original.get("source_manifest"),
                                 lane_semantics="native logical lane" if original else "filename lane, or legacy 1 for unsplit input"))
    if len({r["RGID"] for r in all_rows}) != len(all_rows):
        raise SetupError("read-group IDs are not unique")
    if set(reference_overrides) - first_samples:
        raise SetupError("reference override names samples absent from FASTQs")
    return dict(schema_version=1, inputs=[str(p) for p in roots], samples=sorted(first_samples),
                sample_set_policy="identical across flowcells", read_groups=all_rows, metadata=metadata,
                reference_overrides=reference_overrides,
                identity_policy="exact sample names plus matching LIMS/project/index/reference metadata for multiple inputs",
                library_policy="native named library when available; otherwise preserve legacy WGS library label")


def write_input_plan(plan: dict, directory: Path) -> None:
    fastq = directory / "fastq"
    if fastq.exists() or (directory / "fastq_list.csv").exists() or (directory / "input_manifest.json").exists():
        raise SetupError("refusing to overwrite existing FASTQ setup")
    fastq.mkdir()
    one_per_sample = len(plan["inputs"]) == 1 and len(plan["read_groups"]) == len(plan["samples"])
    for row in plan["read_groups"]:
        for read in (1, 2):
            label = row["RGSM"] if one_per_sample else row["RGID"]
            (fastq / (label + "_R%d_001.fastq.gz" % read)).symlink_to(row["Read%dFile" % read])
    with (directory / "fastq_list.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FASTQ_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: row[k] for k in FASTQ_COLUMNS} for row in plan["read_groups"])
    (directory / "input_manifest.json").write_text(json.dumps(plan, indent=2, sort_keys=True) + "\n")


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
        f'unaligned={json.dumps(",".join(str(p) for p in parse_input_paths(unaligned)))}\nanalysis={json.dumps(str(analysis))}\n'
        'pipeline="8"\nref="hg38"\npaired="2"\nversion="dragen-4.5.4"\n'
        f'staging={json.dumps(str(analysis))}\n'
        f'dragen_node={json.dumps(node_key)}\nmax_dragen_jobs={4 if node_key == "poolv45" else 1}\n'
    )


def verify_generated(
    stage: Path,
    analysis: Path,
    plan: dict,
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
    expected = [{k: str(row[k]) for k in FASTQ_COLUMNS} for row in plan["read_groups"]]
    if rows != expected:
        raise SetupError("generated FASTQ manifest differs from validated read groups")
    if json.loads((stage / "input_manifest.json").read_text()) != plan:
        raise SetupError("generated input provenance differs from validated input")
    if any(not p.is_file() for p in (stage / "fastq").iterdir()):
        raise SetupError("generated FASTQ link is missing or invalid")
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
            if (item.name == "contrast.csv" and preserve_contrast) or (item.name == "reference_overrides.csv" and (analysis / item.name).exists()):
                continue
            os.replace(str(item), item.name, dst_dir_fd=fd)
    finally:
        os.close(fd)


def setup(args: argparse.Namespace) -> None:
    unaligned, analysis, contrast = resolve_arguments(args)
    check_analysis_target(analysis, unaligned)
    override_source = analysis / "reference_overrides.csv"
    overrides = read_reference_overrides(override_source)
    plan = discover_input_plan(unaligned, overrides)
    existing_contrast = analysis / "contrast.csv"
    if contrast and existing_contrast.exists() and contrast != existing_contrast.resolve():
        raise SetupError("use either existing analysis/contrast.csv or --contrast, not both")
    selected_contrast = contrast or (existing_contrast if existing_contrast.exists() else None)
    validate_contrast(selected_contrast, plan["samples"])
    node, partition = validate_node(args.node)
    template_dir = Path(__file__).resolve().parent
    validate_templates(template_dir)
    launcher = load_launcher()

    with tempfile.TemporaryDirectory(prefix=".setup_5base.", dir=analysis.parent) as temp_name:
        stage = Path(temp_name)
        with working_directory(stage):
            try:
                launcher.prepare_dragen_environment("8", "hg38", "2", args.node, "staging02")
                write_input_plan(plan, stage)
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
        if override_source.exists():
            shutil.copy2(override_source, stage / "reference_overrides.csv")
        verify_generated(stage, analysis, plan, node, template_dir)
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
    p.add_argument("unaligned", help="one directory or comma-separated flowcell project directories; all sample sets must match")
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
