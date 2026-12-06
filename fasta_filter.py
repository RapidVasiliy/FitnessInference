"""Filter FASTA records using fields in their identifiers."""

import gzip
import os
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
        self.input_filename = filename
        self.sep = header_sep
        self.cats = {"name": 0} if header_categories is None else dict(header_categories)

    def set_input(self, filename):
        self.input_filename = filename

    def add_header_column(self, name, idx):
        self.cats[name] = idx

    def apply(self, filter_fun, output_filename):
        """Write matching records in input order, replacing output on success."""
        if filter_fun is None:
            print("no filtering fun, aborted apply")
            return

        destination = Path(output_filename)
        with tempfile.NamedTemporaryFile(
            mode="w", dir=destination.parent, delete=False
        ) as output:
            temporary = Path(output.name)
        try:
            with ofunc(self.input_filename, "rt") as source, temporary.open("w") as output:
                records = SeqIO.parse(source, "fasta")
                SeqIO.write((r for r in records if filter_fun(r.name)), output, "fasta")
            os.replace(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)

    def filter_date(self, start_date, end_date, cat="date"):
        """Include dates from start_date up to, but excluding, end_date."""
        if cat not in self.cats:
            print(f"INIT/INPUT ERROR: no {cat} category index set")
            return None
        start = datetime.fromisoformat(start_date)
        end = datetime.fromisoformat(end_date)

        def matches(identifier):
            field = identifier.split(self.sep)[self.cats[cat]]
            return start <= datetime.fromisoformat(field) < end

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
            print(f"INPUT ERROR: starting year {year_from} goes after ending year {year_to} or is equal to it")
            return None
        return self.filter_date(
            f"{year_from - 1}-{self.season_start}",
            f"{year_to - 1}-{self.season_end}",
            date_cat,
        )


# Preserve imports used by scripts based on the original module.
filter = FastaFilter
flu_filter = SeasonalFilter
