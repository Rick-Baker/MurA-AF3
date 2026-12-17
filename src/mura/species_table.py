"""Reading and writing the species/sequence table as a CSV file.

The CSV format here is *our* template (columns listed in
``mura.models.SPECIES_COLUMNS``). Create a blank one with::

    uv run mura species-template data/species.csv

TODO(Rick): your existing list of ~300 species is in a format we haven't seen
yet. Once you share an example, we'll add a converter here (e.g.
``read_ricks_list()``) that turns it into ``Species`` records, so you don't
have to retype anything.
"""

from __future__ import annotations

import csv
from pathlib import Path

from .models import SPECIES_COLUMNS, Species

EXAMPLE_ROW = {
    "mura_id": "SAUR_MurA",
    "species": "Staphylococcus aureus",
    "strain": "NCTC 8325",
    "accession": "",
    "taxid": "93061",
    "clade": "Firmicutes",
    "phylum": "Bacillota",
    "lineage": "Bacteria;Bacillota;Bacilli;Bacillales;Staphylococcaceae",
    "isoform": "MurA",
    "isoform_label": "MurA",
    "sequence": "MDKIVIKGGNKLTGEVKVEGAKNAVLPILTASLL",  # placeholder, not a real full-length sequence
    "notes": "EXAMPLE ROW - replace or delete",
}


def write_template(path: Path) -> None:
    """Write a CSV with the right column headers and one example row."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SPECIES_COLUMNS)
        writer.writeheader()
        writer.writerow(EXAMPLE_ROW)


def read_species_csv(path: Path) -> list[Species]:
    """Read a species CSV and return a list of validated Species.

    All rows are checked before anything is returned. If any row is bad,
    a single ValueError lists every problem with its line number, so you can
    fix them all in one go.
    """
    records: list[Species] = []
    errors: list[str] = []
    seen_ids: set[str] = set()
    with open(path, newline="", encoding="utf-8-sig") as fh:  # -sig handles Excel's BOM
        reader = csv.DictReader(fh)
        missing = {"mura_id", "species", "sequence"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing required column(s): {', '.join(sorted(missing))}")
        # Line 1 is the header, so data starts on line 2.
        for line_no, row in enumerate(reader, start=2):
            if not any((v or "").strip() for v in row.values()):
                continue  # skip blank lines
            try:
                rec = Species.from_row(row)
            except ValueError as exc:
                errors.append(f"line {line_no}: {exc}")
                continue
            if rec.mura_id in seen_ids:
                errors.append(f"line {line_no}: duplicate mura_id {rec.mura_id!r}")
                continue
            seen_ids.add(rec.mura_id)
            records.append(rec)
    if errors:
        raise ValueError(f"{path} has {len(errors)} problem(s):\n  " + "\n  ".join(errors))
    return records
