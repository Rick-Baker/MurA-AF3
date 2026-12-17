"""Reading the "MurA variants" Google Sheet, exported as CSV.

This is the sheet you have been keeping by hand. Export the Overview tab
(File > Download > Comma-separated values) and run::

    uv run mura import-sheet "MurA variants - Overview.csv"

The sheet's shape
-----------------
* Row 1 is the column headings. Two pairs of columns share a heading
  (``AF3 server``, ``AF3 Longleaf``, ``Colabfold``, ``Chai Server`` each appear
  twice) and row 2 says which is which: ``Dimer ipTM`` / ``Tetramer ipTM``.
* Some rows are section headings, with a group name in the first column and
  nothing else, e.g. ``Firmicute/Bacillota - cocci/ovoid``. Every row under one
  of those belongs to that group, which is stored as the ``clade``.
* A data row is any row with a species name. The ``#`` column is only filled
  for the first paralog of an organism, so it is ignored.
* Columns 12-19 hold ipTM values you already have, from four predictors.
  These are kept (see ``mura.db``) rather than thrown away, flagged as coming
  from the sheet rather than from parsed output files.

Stable IDs
----------
The sheet has no ID column, so ``mura_id`` is generated: a four-letter species
code plus the paralog name, e.g. ``BSUB_MurAA``. Where that is not unique --
several organisms share a code, and some organisms have two genes with the
same label -- the locus tag is appended, e.g. ``BAMY_MurA_RBAM_034260``.

IDs are written into the converted CSV. Once you are happy with them, that
CSV is the master copy: edit it rather than re-converting, because changing a
species name or paralog label in the sheet would change its generated ID, and
IDs are what every prediction is linked to.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

from .models import Species, clean_sequence, parse_isoform

# Headings we expect in row 1, mapped to our own column names.
_COLUMN_MAP = {
    "species": "species",
    "phylum": "phylum",
    "source status": "source_status",
    "common lab/reference strain": "strain",
    "firmicute?": "is_firmicute",
    "morphology": "morphology",
    "paralog designation": "isoform_label",
    "locus tag / identifier": "locus_tag",
    "uniprot accession id": "accession",
    "sequence": "sequence",
    "pdb files": "pdb_files",
    "has a tetramer pdb?": "pdb_tetramer",
    "has a monomer pdb?": "pdb_monomer",
}

# Predictor columns: the heading in row 1 -> the source name we store.
_PREDICTOR_MAP = {
    "af3 server": "af_server",
    "af3 longleaf": "local_af3",
    "colabfold": "colabfold",
    "chai server": "chai_server",
}

# Row 2 sub-headings -> number of chains.
_COPIES_MAP = {"monomer iptm": 1, "dimer iptm": 2, "trimer iptm": 3, "tetramer iptm": 4}


@dataclass
class SheetIptm:
    """One ipTM value typed into the sheet, with where it came from."""

    mura_id: str
    source: str   # af_server / local_af3 / colabfold / chai_server
    copies: int   # 2 for dimer, 4 for tetramer
    iptm: float


@dataclass
class SheetImport:
    """Everything read out of the sheet, plus anything that looked wrong."""

    records: list[Species] = field(default_factory=list)
    iptm_values: list[SheetIptm] = field(default_factory=list)
    # Rows we could not use at all, as (line number, reason).
    errors: list[tuple[int, str]] = field(default_factory=list)
    # Rows we kept but that need your eye, as (line number, reason).
    warnings: list[tuple[int, str]] = field(default_factory=list)

    @property
    def without_sequence(self) -> list[Species]:
        return [r for r in self.records if not r.has_sequence]


def species_code(name: str) -> str:
    """A four-letter code for an organism: 'Bacillus subtilis' -> 'BSUB'.

    Genus initial plus the first three letters of the species epithet. Codes
    are not guaranteed unique (Enterococcus faecalis and faecium both give
    EFAE), so read_sheet() adds the locus tag where two rows collide.
    """
    words = [w for w in re.split(r"[^A-Za-z]+", name) if w]
    if not words:
        raise ValueError(f"Cannot make a code from species name {name!r}")
    if len(words) == 1:
        return words[0][:4].upper()
    return (words[0][0] + words[1][:3]).upper()


def _slug(text: str) -> str:
    """Make a string safe for an ID: 'MurZ (MurA2)' -> 'MurZ_MurA2'."""
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9]+", "_", text)).strip("_")


def _candidate_id(row: dict[str, str]) -> str:
    """The ID we would like for a row: species code + paralog label."""
    code = species_code(row["species"])
    label = _slug(row.get("isoform_label", "")) or "MurA"
    if label.lower() in {"single_copy", "singlecopy", "single"}:
        label = "MurA"  # single-copy organisms: the one gene is just 'MurA'
    return f"{code}_{label}"


def _parse_headers(header: list[str], subheader: list[str]):
    """Work out which spreadsheet column holds what.

    Returns (columns, predictors) where columns maps our column name to a
    column index, and predictors is a list of (index, source, copies).
    """
    columns: dict[str, int] = {}
    predictors: list[tuple[int, str, int]] = []
    for i, raw in enumerate(header):
        key = raw.strip().lower()
        if key in _COLUMN_MAP:
            columns[_COLUMN_MAP[key]] = i
        elif key in _PREDICTOR_MAP:
            copies = _COPIES_MAP.get(subheader[i].strip().lower() if i < len(subheader) else "")
            if copies:
                predictors.append((i, _PREDICTOR_MAP[key], copies))
    missing = {"species", "isoform_label", "sequence"} - set(columns)
    if missing:
        raise ValueError(
            "This does not look like the MurA variants sheet: no column headed "
            + ", ".join(sorted(missing))
        )
    return columns, predictors


def read_sheet(path: Path) -> SheetImport:
    """Read the exported sheet into Species records and ipTM values."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 3:
        raise ValueError(f"{path}: not enough rows to be the species sheet.")

    columns, predictors = _parse_headers(rows[0], rows[1])
    result = SheetImport()
    group = ""          # the current section heading
    raw_rows: list[tuple[int, dict[str, str], list[str]]] = []

    for line_no, row in enumerate(rows[2:], start=3):
        def cell(name: str) -> str:
            i = columns.get(name)
            return (row[i].strip() if i is not None and i < len(row) else "")

        # A section heading: text in the first column, nothing in Species.
        if row and row[0].strip() and not cell("species"):
            group = row[0].strip()
            continue
        if not cell("species"):
            continue  # blank row

        values = {name: cell(name) for name in columns}
        values["clade"] = group
        raw_rows.append((line_no, values, row))

    # Generate IDs. Where the same ID comes up twice, fall back to including
    # the locus tag so each gene keeps its own ID.
    wanted: dict[str, list[int]] = {}
    for idx, (_, values, _) in enumerate(raw_rows):
        wanted.setdefault(_candidate_id(values), []).append(idx)

    for base_id, idxs in wanted.items():
        for idx in idxs:
            line_no, values, _ = raw_rows[idx]
            if len(idxs) == 1:
                values["mura_id"] = base_id
            elif values.get("locus_tag"):
                values["mura_id"] = f"{base_id}_{_slug(values['locus_tag'])}"
            elif values.get("accession"):
                values["mura_id"] = f"{base_id}_{_slug(values['accession'])}"
            else:
                # Nothing to tell them apart: number them in sheet order, and
                # say so, because this is the one case where re-converting
                # could shuffle IDs.
                values["mura_id"] = f"{base_id}_{idxs.index(idx) + 1}"
                result.warnings.append((
                    line_no,
                    f"{values['mura_id']}: shares a name with another row and has no "
                    "locus tag or accession, so it was numbered by position. Add a "
                    "locus tag in the sheet to make the ID stable.",
                ))

    # Now build the records.
    seen: set[str] = set()
    for line_no, values, row in raw_rows:
        try:
            parsed = parse_isoform(values.get("isoform_label"))
            if parsed.conflict:
                result.warnings.append((line_no, f"{values['mura_id']}: {parsed.conflict}"))
            clean_sequence(values.get("sequence", ""), allow_empty=True)
            rec = Species(
                mura_id=values["mura_id"],
                species=values["species"],
                sequence=values.get("sequence", ""),
                isoform=parsed.family,
                isoform_label=parsed.label,
                isoform_uncertain=1 if parsed.uncertain else 0,
                strain=values.get("strain", ""),
                accession=values.get("accession", ""),
                locus_tag=values.get("locus_tag", ""),
                clade=values.get("clade", ""),
                phylum=values.get("phylum", ""),
                is_firmicute=_yes_no(values.get("is_firmicute", "")),
                morphology=values.get("morphology", ""),
                source_status=values.get("source_status", ""),
                pdb_files=values.get("pdb_files", ""),
                pdb_tetramer=values.get("pdb_tetramer", ""),
                pdb_monomer=values.get("pdb_monomer", ""),
            )
        except ValueError as exc:
            result.errors.append((line_no, f"{values.get('species', '?')}: {exc}"))
            continue

        if rec.mura_id in seen:
            result.errors.append((line_no, f"duplicate mura_id {rec.mura_id!r}"))
            continue
        seen.add(rec.mura_id)
        result.records.append(rec)

        # The ipTM values already in the sheet.
        for i, source, copies in predictors:
            text = row[i].strip() if i < len(row) else ""
            if not text:
                continue
            try:
                value = float(text)
            except ValueError:
                result.warnings.append(
                    (line_no, f"{rec.mura_id}: ipTM {text!r} is not a number, skipped")
                )
                continue
            result.iptm_values.append(SheetIptm(rec.mura_id, source, copies, value))

    return result


def _yes_no(text: str) -> int | None:
    t = text.strip().lower()
    return 1 if t in {"yes", "y", "true", "1"} else 0 if t in {"no", "n", "false", "0"} else None


def write_species_csv(records: list[Species], path: Path) -> None:
    """Write records out as our own species CSV (the master copy to edit)."""
    from .models import SPECIES_COLUMNS

    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SPECIES_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for rec in records:
            row = rec.to_dict()
            row["isoform"] = rec.isoform.value
            writer.writerow({k: ("" if row.get(k) is None else row.get(k, "")) for k in SPECIES_COLUMNS})
