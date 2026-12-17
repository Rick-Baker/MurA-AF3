"""The data model: what one row of the species/sequence table means.

Every protein we study (one MurA-family gene from one organism) becomes a
``Species`` record. The table can live in a CSV file (easy to edit in Excel)
and is copied into the SQLite database by ``mura import-species``.

Columns of the species table
----------------------------
mura_id        Stable ID, e.g. ``BSUB_MurAA``. Letters, digits, ``_`` and ``-``
               only, because AF3 job names are built from it. Every prediction
               is linked back to this ID, so once set, leave it alone.
species        Binomial name, e.g. ``Staphylococcus aureus``.
strain         Common lab/reference strain, e.g. ``NCTC 8325``.
accession      UniProt accession, e.g. ``P84058``.
locus_tag      Locus tag / gene identifier, e.g. ``BSU36760``. This is what
               tells two paralogs of one organism apart when they share a name.
taxid          Optional NCBI taxonomy ID (whole number).
clade          Grouping label, e.g. ``Firmicute/Bacillota - rods``.
phylum         Phylum name, e.g. ``Bacillota``.
lineage        Optional full lineage, separated by ``;``.
is_firmicute   1, 0, or blank if not recorded.
morphology     Cell shape, e.g. ``Rod``, ``Coccus/ovoid``.
source_status  Where the entry came from in the screen, e.g. ``Original`` or
               ``Additional candidate``.
isoform        Paralog family, normalized to one of:
                 ``MurA``    - MurA, MurA1, MurAA (and MurA-1, MurAA_1 ...)
                 ``MurZ``    - MurZ, MurA2, MurA3, MurAB
                 ``single``  - organism has only one MurA-family gene
                 ``unknown`` - not assigned, or the label contradicts itself
isoform_label  The name exactly as written in the source (e.g. ``MurAA``,
               ``MurA?``, ``MurZ (MurA2)``), so nothing is lost.
isoform_uncertain  1 if the source marked it with a ``?``.
sequence       Amino-acid sequence, one-letter code. Spaces, newlines and a
               trailing ``*`` are removed automatically. May be blank for a
               row whose sequence hasn't been looked up yet.
pdb_files      Related PDB IDs, free text.
pdb_tetramer   Whether a tetramer structure exists, free text.
pdb_monomer    Whether a monomer structure exists, free text.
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
    "locus_tag",
    "taxid",
    "clade",
    "phylum",
    "lineage",
    "is_firmicute",
    "morphology",
    "source_status",
    "isoform",
    "isoform_label",
    "isoform_uncertain",
    "sequence",
    "pdb_files",
    "pdb_tetramer",
    "pdb_monomer",
    "notes",
]


class Isoform(str, Enum):
    """Which MurA-family group a gene belongs to."""

    MURA = "MurA"      # MurA / MurA1 / MurAA - related to e.g. E. coli MurA
    MURZ = "MurZ"      # MurZ / MurA2 / MurA3 / MurAB - firmicute-specific paralog
    SINGLE = "single"  # the organism has only one MurA-family gene
    UNKNOWN = "unknown"


# Every spelling we accept, written in lower case with separators removed,
# mapped to its group. Names like 'MurAA_1' or 'MurA-2' are handled by
# parse_isoform() below, which strips separators and trailing copy numbers.
#
# TODO(Rick): please check the MurZ family list, in particular that 'MurAB'
# belongs there in your scheme, and tell us if any other name should be added.
_ISOFORM_ALIASES = {
    "mura": Isoform.MURA,
    "mura1": Isoform.MURA,
    "muraa": Isoform.MURA,
    "murz": Isoform.MURZ,
    "mura2": Isoform.MURZ,
    "mura3": Isoform.MURZ,
    "murab": Isoform.MURZ,
    "singlecopy": Isoform.SINGLE,
    "single": Isoform.SINGLE,
    # Labels that say "we don't know".
    "": Isoform.UNKNOWN,
    "unknown": Isoform.UNKNOWN,
    "noname": Isoform.UNKNOWN,
}

# The 20 standard amino acids plus X (unknown), U (selenocysteine),
# O (pyrrolysine) and B/Z (ambiguous).
_VALID_RESIDUES = set("ACDEFGHIKLMNPQRSTVWYXUOBZ")
_ID_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")


@dataclass
class IsoformParse:
    """What we worked out from an isoform label such as ``MurZ (MurA2)``."""

    family: Isoform
    label: str              # the label exactly as written
    uncertain: bool = False  # the label carried a '?'
    conflict: str = ""       # set when two names in one label disagree


def parse_isoform(label: str | None) -> IsoformParse:
    """Work out the family from any label used in the screen.

    Handles the real-world variety in the species sheet: separators and copy
    numbers (``MurA-2``, ``MurAA_1``), a question mark meaning "probably"
    (``MurA?``), and labels giving two names for one gene
    (``MurZ (MurA2)``). When the two names disagree -- e.g. ``MurA2/MurA``,
    where MurA2 is in the MurZ family but MurA is not -- the family is left
    unknown and ``conflict`` explains why, rather than quietly picking one.

    >>> parse_isoform("MurAA").family
    <Isoform.MURA: 'MurA'>
    >>> parse_isoform("Single Copy").family
    <Isoform.SINGLE: 'single'>
    >>> parse_isoform("MurA?").uncertain
    True
    """
    original = (label or "").strip()
    uncertain = "?" in original

    # Split labels that give several names for the same gene: 'MurZ (MurA2)',
    # 'MurA2/MurA', 'MurA1/ MurZ'.
    names = [n for n in re.split(r"[/()]", original.replace("?", "")) if n.strip()]
    if not names:
        return IsoformParse(Isoform.UNKNOWN, original, uncertain)

    families: list[tuple[str, Isoform]] = []
    for name in names:
        key = re.sub(r"[^a-z0-9]", "", name.lower())  # 'MurAA_1' -> 'muraa1'
        if key in _ISOFORM_ALIASES:
            families.append((name.strip(), _ISOFORM_ALIASES[key]))
            continue
        # Trailing copy number on a known name: 'muraa1' -> 'muraa' + copy 1.
        stem = key.rstrip("0123456789")
        if stem != key and stem in _ISOFORM_ALIASES:
            families.append((name.strip(), _ISOFORM_ALIASES[stem]))
            continue
        raise ValueError(
            f"Unrecognised isoform name {name.strip()!r} (in {original!r}). "
            "Known names: MurA, MurA1, MurAA, MurZ, MurA2, MurA3, MurAB, "
            "'Single Copy', 'NoName', or blank."
        )

    distinct = {fam for _, fam in families}
    if len(distinct) > 1:
        pairs = ", ".join(f"{name} -> {fam.value}" for name, fam in families)
        return IsoformParse(
            Isoform.UNKNOWN, original, uncertain,
            conflict=f"label {original!r} mixes families ({pairs})",
        )
    return IsoformParse(families[0][1], original, uncertain)


def normalize_isoform(name: str | None) -> Isoform:
    """Just the family for a label, for when you don't need the detail."""
    return parse_isoform(name).family


def clean_sequence(raw: str, allow_empty: bool = False) -> str:
    """Upper-case a sequence and strip whitespace and a trailing stop '*'.

    Raises ValueError if any character is not an amino-acid letter, so typos
    and pasted nucleotide sequences are caught early. With
    ``allow_empty=True`` a blank sequence is accepted, for rows whose sequence
    hasn't been looked up yet.
    """
    seq = re.sub(r"\s+", "", raw or "").upper().rstrip("*")
    if not seq:
        if allow_empty:
            return ""
        raise ValueError("Sequence is empty.")
    bad = sorted(set(seq) - _VALID_RESIDUES)
    if bad:
        raise ValueError(f"Sequence contains invalid characters: {''.join(bad)}")
    return seq


def _flag(value) -> int | None:
    """Read a yes/no cell: 'Yes' -> 1, 'No' -> 0, blank -> None."""
    if value is None or isinstance(value, bool):
        return None if value is None else int(value)
    text = str(value).strip().lower()
    if text in {"yes", "y", "true", "1"}:
        return 1
    if text in {"no", "n", "false", "0"}:
        return 0
    return None


@dataclass
class Species:
    """One MurA-family protein from one organism (one row of the table)."""

    mura_id: str
    species: str
    sequence: str = ""
    isoform: Isoform = Isoform.UNKNOWN
    isoform_label: str = ""
    isoform_uncertain: int | None = None
    strain: str = ""
    accession: str = ""
    locus_tag: str = ""
    taxid: int | None = None
    clade: str = ""
    phylum: str = ""
    lineage: str = ""
    is_firmicute: int | None = None
    morphology: str = ""
    source_status: str = ""
    pdb_files: str = ""
    pdb_tetramer: str = ""
    pdb_monomer: str = ""
    notes: str = ""
    # Filled in automatically from the sequence.
    length: int = field(init=False)

    def __post_init__(self) -> None:
        self.mura_id = self.mura_id.strip()
        if not _ID_PATTERN.match(self.mura_id):
            raise ValueError(
                f"mura_id {self.mura_id!r} must use only letters, digits, '_' or '-'."
            )
        self.species = self.species.strip()
        if not self.species:
            raise ValueError(f"{self.mura_id}: species name is empty.")
        self.sequence = clean_sequence(self.sequence, allow_empty=True)
        self.length = len(self.sequence)
        if not isinstance(self.isoform, Isoform):
            parsed = parse_isoform(str(self.isoform))
            if parsed.conflict:
                raise ValueError(parsed.conflict)
            self.isoform = parsed.family
            if not self.isoform_label:
                self.isoform_label = parsed.label
            if self.isoform_uncertain is None and parsed.uncertain:
                self.isoform_uncertain = 1

    @property
    def has_sequence(self) -> bool:
        """False for rows still waiting for a sequence; those can't be folded."""
        return bool(self.sequence)

    @classmethod
    def from_row(cls, row: dict[str, str]) -> "Species":
        """Build a Species from one CSV row (a dict of column -> text)."""
        def text(key: str) -> str:
            return (row.get(key) or "").strip()

        taxid = text("taxid")
        return cls(
            mura_id=row.get("mura_id", ""),
            species=row.get("species", ""),
            sequence=row.get("sequence", ""),
            isoform=text("isoform"),  # normalized in __post_init__
            isoform_label=text("isoform_label"),
            isoform_uncertain=_flag(text("isoform_uncertain")),
            strain=text("strain"),
            accession=text("accession"),
            locus_tag=text("locus_tag"),
            taxid=int(taxid) if taxid else None,
            clade=text("clade"),
            phylum=text("phylum"),
            lineage=text("lineage"),
            is_firmicute=_flag(text("is_firmicute")),
            morphology=text("morphology"),
            source_status=text("source_status"),
            pdb_files=text("pdb_files"),
            pdb_tetramer=text("pdb_tetramer"),
            pdb_monomer=text("pdb_monomer"),
            notes=text("notes"),
        )

    def to_dict(self) -> dict:
        d = asdict(self)
        d["isoform"] = self.isoform.value
        return d
