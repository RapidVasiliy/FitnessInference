import gzip
import tempfile
import unittest
from pathlib import Path

from fasta_filter import FastaFilter, flu_filter


class FastaFilterTests(unittest.TestCase):
    def test_date_range_and_order(self):
        records = ">z|2024-01-20 description\nAC\n>a|2024-01-01\nGT\n"
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "output.fa"
            for suffix, opener in [(".fa", open), (".fa.gz", gzip.open)]:
                with self.subTest(suffix=suffix):
                    source = Path(directory) / ("input" + suffix)
                    with opener(source, "wt") as stream:
                        stream.write(records + ">b|2024-02-01\nAA\n")
                    reader = FastaFilter(source, {"date": 1})
                    reader.apply(reader.filter_date("2024-01-01", "2024-02-01"), output)
                    self.assertEqual(output.read_text(), records)

    def test_unknown_date_field_preserves_output(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "output.fa"
            output.write_text("previous result")
            reader = FastaFilter(Path(directory) / "input.fa", {"date": 1})
            with self.assertRaisesRegex(ValueError, "collection_date"):
                reader.apply(reader.filter_date("2024-01-01", "2024-02-01", "collection_date"), output)
            self.assertEqual(output.read_text(), "previous result")

    def test_invalid_date_preserves_output(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.fa"
            output = Path(directory) / "output.fa"
            source.write_text(">ok|2024-01-15\nAC\n>a|invalid\nAC\n")
            output.write_text("previous result")
            reader = FastaFilter(source, {"date": 1})
            with self.assertRaisesRegex(ValueError, r"input\.fa.*a\|invalid.*field 'date'"):
                reader.apply(reader.filter_date("2024-01-01", "2024-02-01"), output)
            self.assertEqual(output.read_text(), "previous result")
            self.assertEqual(set(source.parent.iterdir()), {source, output})

    def test_missing_header_column(self):
        reader = FastaFilter("samples.fa", {"date": 2})
        matches = reader.filter_date("2024-01-01", "2024-02-01")
        with self.assertRaisesRegex(ValueError, r"samples\.fa.*sample1.*'date'.*index 2"):
            matches("sample1|other")

    def test_empty_separator(self):
        with self.assertRaisesRegex(ValueError, "separator"):
            FastaFilter("unused", header_sep="")

    def test_invalid_filter_arguments(self):
        reader = flu_filter("unused", {"date": 1})
        with self.assertRaisesRegex(ValueError, "function"):
            reader.apply(None, "unused")
        with self.assertRaisesRegex(ValueError, "Start date"):
            reader.filter_date("2024-02-01", "2024-01-01")
        with self.assertRaisesRegex(ValueError, "season year"):
            reader.filter_seasons(2024, 2024)

    def test_season_boundaries_and_independent_columns(self):
        reader = flu_filter("unused")
        reader.add_header_column("date", 1)
        self.assertNotIn("date", flu_filter("unused").cats)
        matches = reader.filter_seasons(2023, 2024)
        self.assertTrue(matches("a|2022-09-01"))
        self.assertTrue(matches("b|2023-05-30"))
        self.assertFalse(matches("c|2023-05-31"))

    def test_header_column_indices(self):
        with self.assertRaisesRegex(ValueError, "date"):
            FastaFilter("unused", {"date": "1"})
        reader = FastaFilter("unused", {"date": -1})
        with self.assertRaisesRegex(ValueError, "date"):
            reader.add_header_column("date", 1.5)
        matches = reader.filter_date("2024-01-01", "2024-02-01")
        self.assertTrue(matches("sample|other|2024-01-15"))

    def test_timezone_consistency(self):
        reader = FastaFilter("samples.fa", {"date": 1})
        start = "2024-01-01T00:00:00+00:00"
        end = "2024-01-02T00:00:00+00:00"
        with self.assertRaisesRegex(ValueError, "UTC offset"):
            reader.filter_date(start, "2024-01-02")
        matches = reader.filter_date(start, end)
        with self.assertRaisesRegex(ValueError, "samples.fa.*sample.*UTC offset"):
            matches("sample|2024-01-01")
        self.assertTrue(matches("sample|2024-01-01T03:00:00+03:00"))
        self.assertFalse(matches("sample|2024-01-02T03:00:00+03:00"))

    def test_in_place_filtering(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "samples.fa"
            retained = ">first|2024-01-15\nAC\n"
            reader = FastaFilter(path, {"date": 1})
            matches = reader.filter_date("2024-01-01", "2024-02-01")

            original = retained + ">broken\nGT\n"
            path.write_text(original)
            with self.assertRaisesRegex(ValueError, "broken"):
                reader.apply(matches, path)
            self.assertEqual(path.read_text(), original)

            path.write_text(retained + ">second|2024-02-01\nGT\n")
            reader.apply(matches, path)
            self.assertEqual(path.read_text(), retained)
            self.assertEqual(list(path.parent.iterdir()), [path])
