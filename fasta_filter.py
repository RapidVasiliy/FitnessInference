"""Filter FASTA records using fields in their identifiers."""

import gzip
import os
import operator
import tempfile
from datetime import datetime
from pathlib import Path

from Bio import SeqIO


def ofunc(fname, mode):
    """Open plain or gzip-compressed input."""
    opener = gzip.open if str(fname).endswith(".gz") else open
    return opener(fname, mode)


class FastaFilter:
    def __init__(self, filename, header_categories=None, header_sep="|"):
        if header_sep == "":
            raise ValueError("Header separator must be nonempty")
        self.input_filename = filename
        self.sep = header_sep
        categories = {"name": 0} if header_categories is None else dict(header_categories)
        self.cats = {}
        for name, index in categories.items():
            self.add_header_column(name, index)

    def set_input(self, filename):
        self.input_filename = filename

    def add_header_column(self, name, idx):
        try:
            self.cats[name] = operator.index(idx)
        except TypeError as exc:
            raise ValueError(f"Column index for {name!r} must be an integer") from exc

    def apply(self, filter_fun, output_filename):
        """Write matching records in input order, replacing output on success."""
        if filter_fun is None:
            raise ValueError("A filter function is required")

        destination = Path(output_filename)
        output = tempfile.NamedTemporaryFile(mode="w", dir=destination.parent, delete=False)
        temporary = Path(output.name)
        try:
            with output, ofunc(self.input_filename, "rt") as source:
                records = SeqIO.parse(source, "fasta")
                SeqIO.write((r for r in records if filter_fun(r.name)), output, "fasta")
            os.replace(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)

    def filter_date(self, start_date, end_date, cat="date"):
        """Include dates from start_date up to, but excluding, end_date."""
        if cat not in self.cats:
            raise ValueError(f"Unknown date field {cat!r}")
        start = datetime.fromisoformat(start_date)
        end = datetime.fromisoformat(end_date)

        has_offset = start.tzinfo is not None
        if has_offset != (end.tzinfo is not None):
            raise ValueError("Both date bounds must include a UTC offset or both omit it")
        if start >= end:
            raise ValueError("Start date must precede end date")

        def matches(identifier):
            index = self.cats[cat]
            try:
                field = identifier.split(self.sep)[index]
            except IndexError as exc:
                raise ValueError(
                    f"{self.input_filename}: record {identifier!r} lacks field {cat!r} at index {index}"
                ) from exc
            try:
                date = datetime.fromisoformat(field)
            except ValueError as exc:
                raise ValueError(
                    f"{self.input_filename}: record {identifier!r} has invalid date {field!r} in field {cat!r}"
                ) from exc
            if has_offset != (date.tzinfo is not None):
                raise ValueError(
                    f"{self.input_filename}: record {identifier!r} field {cat!r} and date "
                    "bounds must consistently include or omit UTC offsets"
                )
            return start <= date < end

        return matches


class SeasonalFilter(FastaFilter):
    def __init__(
        self, filename, header_categories=None, header_sep="|",
        season_start="09-01", season_end="05-31",
    ):
        super().__init__(filename, header_categories, header_sep)
        self.season_start = season_start
        self.season_end = season_end

    def filter_seasons(self, year_from, year_to, date_cat="date"):
        if year_from >= year_to:
            raise ValueError("Starting season year must precede ending year")
        return self.filter_date(
            f"{year_from - 1}-{self.season_start}",
            f"{year_to - 1}-{self.season_end}",
            date_cat,
        )


# Preserve imports used by scripts based on the original module.
filter = FastaFilter
flu_filter = SeasonalFilter
