"""The data model: what one row of the species/sequence table means.

Every protein we study (one MurA or MurZ sequence from one species) becomes a
``Species`` record. The table can live in a CSV file (easy to edit in Excel)
and is copied into the SQLite database by ``mura import-species``.

Columns of the species table
----------------------------
mura_id        Stable ID you choose once and never change, e.g. ``SAUR_MurA``.
               Letters, digits, ``_`` and ``-`` only (AF3 job names are built
               from it). Every prediction is linked back to this ID.
species        Binomial name, e.g. ``Staphylococcus aureus``.
strain         Optional strain, e.g. ``NCTC 8325``.
accession      Protein accession (UniProt or NCBI), e.g. ``P84058``.
taxid          Optional NCBI taxonomy ID (whole number).
clade          Your own grouping label, e.g. ``Firmicutes`` or ``Bacillota``.
phylum         Phylum name.
lineage        Optional full lineage, separated by ``;``.
isoform        Paralog family. Accepts the many names used in the
               literature and stores one of ``MurA`` / ``MurZ`` / ``unknown``:
                 MurA family: MurA, MurA1, MurAA
                 MurZ family: MurZ, MurA2, MurA3, MurAB
isoform_label  The name as written in the source (e.g. ``MurAA``), kept so
               nothing is lost when ``isoform`` is normalised.
sequence       Amino-acid sequence, one-letter code. Spaces, newlines and a
               trailing ``*`` are removed automatically.
notes          Free text.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from enum import Enum

# Columns in the order they appear in the CSV template.
SPECIES_COLUMNS = [
    "mura_id",
    "species",
    "strain",
    "accession",
    "taxid",
    "clade",
    "phylum",
    "lineage",
    "isoform",
    "isoform_label",
    "sequence",
    "notes",
]


class Isoform(str, Enum):
    """The two MurA paralog families (plus 'unknown' when unassigned)."""

    MURA = "MurA"  # MurA / MurA1 / MurAA - related to e.g. E. coli MurA
    MURZ = "MurZ"  # MurZ / MurA2 / MurA3 - firmicute-specific paralog
    UNKNOWN = "unknown"


# Every spelling we accept, written in lower case, mapped to its family.
# TODO(Rick): check this list. In particular, confirm "MurAB" belongs with
# MurZ in your naming scheme, and add any other names you meet.
_ISOFORM_ALIASES = {
    "mura": Isoform.MURA,
    "mura1": Isoform.MURA,
    "muraa": Isoform.MURA,
    "murz": Isoform.MURZ,
    "mura2": Isoform.MURZ,
    "mura3": Isoform.MURZ,
    "murab": Isoform.MURZ,
    "": Isoform.UNKNOWN,
    "unknown": Isoform.UNKNOWN,
}

# The 20 standard amino acids plus X (unknown), U (selenocysteine),
# O (pyrrolysine) and B/Z (ambiguous).
_VALID_RESIDUES = set("ACDEFGHIKLMNPQRSTVWYXUOBZ")
_ID_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")


def normalize_isoform(name: str | None) -> Isoform:
    """Turn any accepted isoform name into its family.

    >>> normalize_isoform("MurAA")
    <Isoform.MURA: 'MurA'>
    >>> normalize_isoform("mura2")
    <Isoform.MURZ: 'MurZ'>
    """
    key = (name or "").strip().lower()
    if key not in _ISOFORM_ALIASES:
        raise ValueError(
            f"Unrecognised isoform name {name!r}. Expected one of: "
            "MurA, MurA1, MurAA, MurZ, MurA2, MurA3, MurAB (or leave blank)."
        )
    return _ISOFORM_ALIASES[key]


def clean_sequence(raw: str) -> str:
    """Upper-case a sequence and strip whitespace and a trailing stop '*'.

    Raises ValueError if any character is not an amino-acid letter, so typos
    and pasted DNA headers are caught early.
    """
    seq = re.sub(r"\s+", "", raw or "").upper().rstrip("*")
    if not seq:
        raise ValueError("Sequence is empty.")
    bad = sorted(set(seq) - _VALID_RESIDUES)
    if bad:
        raise ValueError(f"Sequence contains invalid characters: {''.join(bad)}")
    return seq


@dataclass
class Species:
    """One MurA-family protein from one organism (one row of the table)."""

    mura_id: str
    species: str
    sequence: str
    isoform: Isoform = Isoform.UNKNOWN
    isoform_label: str = ""
    strain: str = ""
    accession: str = ""
    taxid: int | None = None
    clade: str = ""
    phylum: str = ""
    lineage: str = ""
    notes: str = ""
    # Filled in automatically from the sequence.
    length: int = field(init=False)

    def __post_init__(self) -> None:
        self.mura_id = self.mura_id.strip()
        if not _ID_PATTERN.match(self.mura_id):
            raise ValueError(
                f"mura_id {self.mura_id!r} must use only letters, digits, '_' or '-'."
            )
        if not self.species.strip():
            raise ValueError(f"{self.mura_id}: species name is empty.")
        self.sequence = clean_sequence(self.sequence)
        self.length = len(self.sequence)
        if not isinstance(self.isoform, Isoform):
            if not self.isoform_label:
                self.isoform_label = str(self.isoform)
            self.isoform = normalize_isoform(str(self.isoform))

    @classmethod
    def from_row(cls, row: dict[str, str]) -> "Species":
        """Build a Species from one CSV row (a dict of column -> text)."""
        taxid = (row.get("taxid") or "").strip()
        return cls(
            mura_id=row.get("mura_id", ""),
            species=row.get("species", ""),
            sequence=row.get("sequence", ""),
            isoform=row.get("isoform", ""),  # normalised in __post_init__
            isoform_label=(row.get("isoform_label") or "").strip(),
            strain=(row.get("strain") or "").strip(),
            accession=(row.get("accession") or "").strip(),
            taxid=int(taxid) if taxid else None,
            clade=(row.get("clade") or "").strip(),
            phylum=(row.get("phylum") or "").strip(),
            lineage=(row.get("lineage") or "").strip(),
            notes=(row.get("notes") or "").strip(),
        )

    def to_dict(self) -> dict:
        d = asdict(self)
        d["isoform"] = self.isoform.value
        return d
