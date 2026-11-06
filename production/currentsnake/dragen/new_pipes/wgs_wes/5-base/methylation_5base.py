"""DRAGEN 5-base methylation reporting and archive planning (Python 3.7+)."""
import csv
import glob
import json
import math
import os
import shlex


def methylation_metric_files(analysis):
    files = []
    for prefix in ("Sample_", "Pair_"):
        files.extend(glob.glob(os.path.join(analysis, prefix + "*", "*.methyl_metrics.csv")))
    return sorted(set(files))


def read_methylation_metrics(analysis):
    """Use global summaries only; never average or overwrite per-RG rates."""
    calls, controls = [], []
    for path in methylation_metric_files(analysis):
        unit = os.path.basename(path)[:-len(".methyl_metrics.csv")]
        groups = {}
        with open(path, newline="") as handle:
            for number, row in enumerate(csv.reader(handle), 1):
                if not row or row[0] not in ("METHYL CALLING", "METHYL QC"):
                    continue
                if len(row) < 4:
                    raise ValueError("Malformed methylation metric at {}:{}".format(path, number))
                key = (row[0], row[1])
                metrics = groups.setdefault(key, {})
                if row[2] in metrics:
                    raise ValueError("Duplicate methylation summary metric in {}: {}".format(path, row[:3]))
                try:
                    value = int(row[3]) if row[3].lstrip("-").isdigit() else float(row[3])
                    if not math.isfinite(value):
                        raise ValueError("Non-finite value")
                except ValueError:
                    if row[3] not in ("NA", "N/A", "NaN", "nan"):
                        raise ValueError("Invalid methylation value at {}:{}".format(path, number))
                    value = None
                metrics[row[2]] = value
        if not any(key[0] == "METHYL CALLING" for key in groups):
            raise ValueError("No sample-wide METHYL CALLING summary in " + path)
        for (category, group), metrics in sorted(groups.items()):
            required = ["Total Pairs", "Mapping efficiency (%)", "Total number of C's analyzed"]
            missing = [key for key in required if key not in metrics]
            if missing:
                raise ValueError("Missing methylation summaries in {}: {}".format(path, missing))
            record = (unit, group, metrics, os.path.relpath(path, analysis).replace(os.sep, "/"))
            (calls if category == "METHYL CALLING" else controls).append(record)
    return calls, controls


def methylation_columns():
    columns = [
        ("Total pairs", "Total Pairs", "count"),
        ("Unique best alignments", "Number of alignments with unique best hit", "count"),
        ("Mapping efficiency (%)", "Mapping efficiency (%)", "rate"),
        ("C observations analyzed", "Total number of C's analyzed", "count"),
    ]
    for context in ("CpG", "CHG", "CHH", "unknown"):
        columns.extend([
            (context + " methylated C observations", "Methylated C's in " + context + " context", "count"),
            (context + " unmethylated C observations", "Unmethylated C's in " + context + " context", "count"),
            (context + " methylation (%)", "% of C's methylated in " + context + " context", "rate"),
        ])
    return columns


def add_methylation_worksheets(workbook, analysis):
    calls, controls = read_methylation_metrics(analysis)
    if not calls:
        raise ValueError("No *.methyl_metrics.csv files found under Sample_*/Pair_* in " + analysis)
    header = workbook.add_format({"font_name": "Calibri", "font_size": 11, "bold": True,
                                  "text_wrap": True, "valign": "vcenter", "bg_color": "#D9E2F3"})
    text = workbook.add_format({"font_name": "Calibri", "font_size": 11})
    count = workbook.add_format({"font_name": "Calibri", "font_size": 11, "num_format": "#,##0"})
    rate = workbook.add_format({"font_name": "Calibri", "font_size": 11, "num_format": "0.00"})
    columns = methylation_columns()
    for name, records, group_label in [("MethylMetrics", calls, "Methylation group"),
                                        ("MethylQC", controls, "Control")]:
        sheet = workbook.add_worksheet(name)
        sheet.freeze_panes(2, 2)
        sheet.set_row(0, 32)
        sheet.set_row(1, 64)
        sheet.set_column(0, 0, 30)
        sheet.set_column(1, 1, 30 if name == "MethylQC" else 20)
        sheet.set_column(2, len(columns) + 1, 20)
        sheet.set_column(len(columns) + 2, len(columns) + 2, 65)
        sheet.merge_range(0, 0, 0, len(columns) + 2,
                          "DRAGEN combined summaries. C observations are not unique genomic sites. "
                          "Context methylation (%) = methylated / (methylated + unmethylated) in that context. "
                          "Rates use a 0-100 scale; NA means unavailable.", text)
        headers = ["Sample / analysis unit", group_label] + [c[0] for c in columns] + ["Source metrics"]
        for col, label in enumerate(headers):
            sheet.write_string(1, col, label, header)
        for row, (unit, group, metrics, source) in enumerate(records, 2):
            sheet.write_string(row, 0, unit, text)
            sheet.write_string(row, 1, group or "Sample", text)
            for col, (_, key, kind) in enumerate(columns, 2):
                value = metrics.get(key)
                if value is None:
                    sheet.write_string(row, col, "NA", text)
                else:
                    sheet.write_number(row, col, value, count if kind == "count" else rate)
            sheet.write_string(row, len(headers) - 1, source, text)
        sheet.autofilter(1, 0, max(1, len(records) + 1), len(headers) - 1)
    return len(calls), len(controls)


def methylation_archive_members(analysis):
    """Inventory filenames only; do not open BAMs or cytosine reports."""
    patterns = ("*.methyl_metrics.csv", "*.CX_report.txt", "*.CX_report.txt.gz",
                "*.CX_report.txt.gz.tbi", "*.CX_report.txt.gz.csi", "*.M-bias.txt",
                "*.M-bias.txt.gz", "*.CG_report.txt", "*.CG_report.txt.gz",
                "*.CHG_report.txt", "*.CHG_report.txt.gz", "*.CHH_report.txt",
                "*.CHH_report.txt.gz")
    members = set()
    for prefix in ("Sample_", "Pair_"):
        for pattern in patterns:
            for path in glob.glob(os.path.join(analysis, prefix + "*", pattern)):
                if os.path.isfile(path):
                    members.add(os.path.relpath(path, analysis))
    return sorted(members)


def plan_methylation_archive(analysis, archive_dir, reference_genome, reference_annotation):
    """Write an inventory and DME metadata; return shell text, never run tar/upload."""
    members = methylation_archive_members(analysis)
    if not members:
        raise ValueError("No methylation outputs to archive in " + analysis)
    # Fail before planning delivery when a metrics-producing unit has no native cytosine report.
    for metric in methylation_metric_files(analysis):
        folder = os.path.dirname(metric)
        if not glob.glob(os.path.join(folder, "*.CX_report.txt")) and not glob.glob(os.path.join(folder, "*.CX_report.txt.gz")):
            raise ValueError("Missing native CX_report for " + folder)
    archive = os.path.join(archive_dir, "methylation_calling.tar")
    manifest = archive + ".members.nul"
    with open(manifest, "wb") as handle:
        for member in members:
            handle.write(os.fsencode(member) + b"\0")
    attributes = [("object_name", "methylation_calling.tar"), ("file_type", "TAR"),
                  ("reference_genome", reference_genome), ("reference_annotation", reference_annotation),
                  ("software_tool", "Dragen"), ("data_compression_status", "Not Compressed")]
    with open(archive + ".metadata.json", "w") as handle:
        json.dump({"metadataEntries": [{"attribute": k, "value": v} for k, v in attributes]}, handle, indent=2)
        handle.write("\n")
    # A temporary archive prevents failed tar from replacing an existing complete archive.
    command = "methylation_tmp=$(mktemp {}) || exit 1\n".format(shlex.quote(os.path.abspath(archive) + ".partial.XXXXXX"))
    command += 'tar -chf "$methylation_tmp" -C {} --null --verbatim-files-from -T {} && mv -f -- "$methylation_tmp" {} || exit 1\n'.format(
        shlex.quote(os.path.abspath(analysis)), shlex.quote(os.path.abspath(manifest)), shlex.quote(os.path.abspath(archive)))
    return archive, command, members
