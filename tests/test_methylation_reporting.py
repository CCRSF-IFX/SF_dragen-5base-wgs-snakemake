"""Synthetic, standard-library checks; no archives or uploads are executed."""
import csv
import importlib.util
import json
import pathlib
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
MODULE = ROOT / 'production/currentsnake/dragen/new_pipes/wgs_wes/5-base/methylation_5base.py'
spec = importlib.util.spec_from_file_location('methylation_5base', MODULE)
methyl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(methyl)


def records(category='METHYL CALLING', group=''):
    return [[category, group, 'Total Pairs', '100', '100.00'],
            [category, group, 'Number of alignments with unique best hit', '90', '90.00'],
            [category, group, 'Mapping efficiency (%)', '90.00'],
            [category, group, "Total number of C's analyzed", '400'],
            [category, group, "Methylated C's in CpG context", '80', '20.00'],
            [category, group, "Unmethylated C's in CpG context", '20', '5.00'],
            [category, group, "% of C's methylated in CpG context", '80.00']]


class Sheet:
    def __init__(self):
        self.cells = {}

    def write_string(self, row, col, value, *args):
        self.cells[row, col] = value

    write_number = write_string

    def __getattr__(self, name):
        return lambda *args, **kwargs: None


class Workbook:
    def __init__(self):
        self.sheets = {}

    def add_worksheet(self, name):
        self.sheets[name] = Sheet()
        return self.sheets[name]

    def add_format(self, options):
        return options


class MethylationReportingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = pathlib.Path(self.temp.name)
        self.unit = self.root / 'Sample_TUMOR_A'
        self.unit.mkdir()
        self.metric = self.unit / 'TUMOR_A.methyl_metrics.csv'

    def tearDown(self):
        self.temp.cleanup()

    def write(self, rows):
        with self.metric.open('w', newline='') as handle:
            csv.writer(handle).writerows(rows)

    def test_combined_summary_ignores_run_specific_ids(self):
        self.write(records() + [['METHYL CALLING PER RG', 'TUMOR_A.RUN_A.L1', 'Total Pairs', '25'],
                                ['METHYL CALLING PER RG', 'TUMOR_A.RUN_B.L2', 'Total Pairs', '75']])
        calls, controls = methyl.read_methylation_metrics(str(self.root))
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0][2]['Total Pairs'], 100)
        self.assertEqual(calls[0][2]["% of C's methylated in CpG context"], 80)
        self.assertEqual(controls, [])

    def test_controls_are_separate(self):
        self.write(records() + records('METHYL QC', 'lambda_unmethylated_control') +
                   records('METHYL QC', 'puc19_methylated_control'))
        calls, controls = methyl.read_methylation_metrics(str(self.root))
        self.assertEqual(len(calls), 1)
        self.assertEqual(len(controls), 2)

    def test_paired_groups_remain_distinct(self):
        self.write(records(group='tumor') + records(group='normal'))
        calls, _ = methyl.read_methylation_metrics(str(self.root))
        self.assertEqual({r[1] for r in calls}, {'tumor', 'normal'})

    def test_missing_global_summary_fails(self):
        self.write([['METHYL CALLING PER RG', 'RUN_A', 'Total Pairs', '10']])
        with self.assertRaisesRegex(ValueError, 'No sample-wide'):
            methyl.read_methylation_metrics(str(self.root))

    def test_duplicate_summary_fails(self):
        self.write(records() + [records()[0]])
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            methyl.read_methylation_metrics(str(self.root))

    def test_sheet_rates_are_context_rates_not_all_c_fractions(self):
        self.write(records())
        book = Workbook()
        self.assertEqual(methyl.add_methylation_worksheets(book, str(self.root)), (1, 0))
        sheet = book.sheets['MethylMetrics']
        self.assertEqual(sheet.cells[2, 8], 80)  # CpG methylation %, not CSV fifth-field 20%.
        self.assertEqual(sheet.cells[2, 11], 'NA')  # Missing CHG rate is not zero.

    def test_archive_inventory_and_metadata_without_creating_tar(self):
        self.write(records())
        for name in ['TUMOR_A_tumor.CX_report.txt.gz', 'TUMOR_A_tumor.control.CX_report.txt.gz',
                     'TUMOR_A_tumor.M-bias.txt', 'TUMOR_A_tumor.bam', 'reads.fastq.gz']:
            (self.unit / name).write_bytes(b'fixture')
        archive_dir = self.root / 'delivery with spaces'
        archive_dir.mkdir()
        archive, command, members = methyl.plan_methylation_archive(str(self.root), str(archive_dir), 'hg38', 'hg38')
        self.assertEqual(len(members), 4)
        self.assertFalse(any(p.endswith(('.bam', '.fastq.gz')) for p in members))
        self.assertFalse(pathlib.Path(archive).exists())
        self.assertEqual(pathlib.Path(archive + '.members.nul').read_bytes().count(b'\0'), 4)
        self.assertIn('--verbatim-files-from', command)
        self.assertIn('&& mv -f', command)
        metadata = json.loads(pathlib.Path(archive + '.metadata.json').read_text())
        self.assertIn({'attribute': 'object_name', 'value': 'methylation_calling.tar'}, metadata['metadataEntries'])

    def test_missing_cytosine_report_fails_archive_plan(self):
        self.write(records())
        with self.assertRaisesRegex(ValueError, 'Missing native CX_report'):
            methyl.plan_methylation_archive(str(self.root), str(self.root), 'hg38', 'hg38')


if __name__ == '__main__':
    unittest.main()
