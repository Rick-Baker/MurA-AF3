"""Find candidate MurA / MurZ sequences in UniProt for species that have none.

Roughly a fifth of the species table has no sequence yet. This module fills
those gaps from the UniProt REST API, but everything it produces is a
**candidate for manual verification**, never a finished record: accessions,
sequences, names, lengths and taxids all come straight from UniProt, each one
keeps the URL of the entry it came from, and nothing is ever written over a
sequence that is already there.

Why the isoform is called by alignment and not by gene name
-----------------------------------------------------------
UniProt gene names cannot separate the two firmicute paralogs. ``murZ`` is
also a historical synonym of *murA* in *E. coli*, *Yersinia*, *Corynebacterium*
and others, and most unreviewed entries label both paralogs simply ``murA``.
So each hit is scored by global-alignment percent identity against three
reviewed references:

======  ============  ==============  ==================================
P84058  MurA1/MurAA   S. aureus N315  firmicute MurA isoform
P65456  MurA2/MurZ    S. aureus N315  firmicute MurZ isoform
P0A749  MurA          E. coli K-12    non-firmicute MurA
======  ============  ==============  ==================================

A firmicute hit is assigned an isoform only when one of the two S. aureus
references wins by at least ``MARGIN`` percentage points. Otherwise it is
reported as ambiguous, with both scores, for review. Nothing is guessed.
"""

from __future__ import annotations

import csv
import hashlib
import os
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

from .models import Isoform, Species, clean_sequence

API = "https://rest.uniprot.org"
USER_AGENT = "mura-af3/0.1 (UniProt REST client)"

REFERENCES = {
    "MurA_firmicute": "P84058",
    "MurZ_firmicute": "P65456",
    "MurA_ecoli": "P0A749",
}

#: Percentage points by which one reference must beat the other before a
#: firmicute hit is called MurA or MurZ.
MARGIN = 4.0

#: Plausible full-length MurA. Actinomycetota run long (C. acnes is 508 aa),
#: so the window is generous; anything outside ~405-440 is flagged in the notes.
MIN_LEN, MAX_LEN = 330, 600
TYPICAL_LEN = (400, 460)

ENTRY_FIELDS = ",".join([
    "accession", "id", "reviewed", "protein_name", "gene_names",
    "organism_name", "organism_id", "length", "sequence",
    "xref_proteomes", "lineage", "annotation_score",
])
TAX_FIELDS = "id,scientific_name,rank,lineage"

UNVERIFIED = "CANDIDATE - UNVERIFIED"

#: Columns of the evidence file written beside the filled species table.
EVIDENCE_COLUMNS = [
    "mura_id", "species", "strain_in_table", "status",
    "accession", "entry_name", "reviewed", "protein_name", "gene_names",
    "organism", "taxid", "length", "in_reference_proteome",
    "strain_matches_table", "isoform_call", "isoform_confidence",
    "pid_to_MurA_Saureus_P84058", "pid_to_MurZ_Saureus_P65456",
    "pid_to_MurA_Ecoli_P0A749", "other_copies_same_strain",
    "uniprot_url", "notes", "sequence",
]


# ---------------------------------------------------------------------------
# HTTP, with an on-disk cache so a rerun is quick and gives the same answer
# ---------------------------------------------------------------------------

def _get(url: str, cache_dir: Path | None, tries: int = 4) -> str:
    cache_file = None
    if cache_dir:
        digest = hashlib.sha256(url.encode()).hexdigest()
        cache_file = Path(cache_dir) / f"{digest}.txt"
        if cache_file.exists():
            return cache_file.read_text()
    last_error = None
    for attempt in range(tries):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=60) as response:
                body = response.read().decode("utf-8")
            if cache_file:
                cache_file.parent.mkdir(parents=True, exist_ok=True)
                cache_file.write_text(body)
            return body
        except Exception as exc:  # transient network error, 429 or 5xx
            last_error = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"UniProt request failed after {tries} tries: {url}: {last_error}")


def search(query: str, cache_dir: Path | None, fields: str = ENTRY_FIELDS,
           size: int = 500, endpoint: str = "uniprotkb") -> list[dict]:
    url = (f"{API}/{endpoint}/search?query={urllib.parse.quote(query)}"
           f"&format=tsv&fields={fields}&size={size}")
    return list(csv.DictReader(_get(url, cache_dir).splitlines(), delimiter="\t"))


def reference_sequences(cache_dir: Path | None) -> dict[str, str]:
    out = {}
    for label, accession in REFERENCES.items():
        fasta = _get(f"{API}/uniprotkb/{accession}.fasta", cache_dir)
        out[label] = "".join(fasta.splitlines()[1:])
    return out


# ---------------------------------------------------------------------------
# Alignment
# ---------------------------------------------------------------------------

def make_aligner():
    """A BLOSUM62 global aligner with affine gaps (BLAST-like penalties)."""
    from Bio import Align
    from Bio.Align import substitution_matrices

    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"
    return aligner


def percent_identity(aligner, a: str, b: str) -> float:
    """Identity over the longer sequence, from the best global alignment."""
    if not a or not b:
        return 0.0
    alignment = aligner.align(a, b)[0]
    top, bottom = alignment[0], alignment[1]
    identical = sum(1 for x, y in zip(top, bottom) if x == y and x != "-")
    return 100.0 * identical / max(len(a), len(b))


# ---------------------------------------------------------------------------
# Taxonomy
# ---------------------------------------------------------------------------

def _stem(epithet: str) -> str:
    """Trim a Latin gender ending so 'limnophilus' still matches 'limnophila'."""
    return epithet[:-2] if len(epithet) > 6 else epithet


def resolve_taxon(species: str, cache_dir: Path | None) -> tuple[str, str, str]:
    """Return ``(taxid, scientific_name, note)`` for a species name.

    Names in the table are not always UniProt's current scientific name: genera
    get split (*Borrelia* -> *Borreliella*), species renamed (*Rhodobacter
    sphaeroides* -> *Cereibacter sphaeroides*), and some rows carry a strain
    suffix. An exact match is tried first, then progressively looser queries.
    Anything but an exact match is spelled out in the note, for review.
    """
    name = species.strip()
    rows = search(f'scientific:"{name}"', cache_dir, fields=TAX_FIELDS, size=25,
                  endpoint="taxonomy")
    exact = [r for r in rows if r["Scientific name"].strip().lower() == name.lower()]
    if exact:
        return exact[0]["Taxon Id"], exact[0]["Scientific name"], ""

    parts = name.split()
    epithet = parts[1].lower() if len(parts) > 1 else ""
    attempts: list[tuple[str, str]] = []
    if len(parts) > 2 and epithet != "sp.":
        binomial = " ".join(parts[:2])
        attempts.append((f'scientific:"{binomial}"',
                         f'dropped the strain suffix and searched "{binomial}"'))
    attempts.append((f'"{name}"', "matched by free-text taxonomy search, not by scientific name"))
    if epithet and epithet != "sp.":
        attempts.append((f'"{epithet}"', "matched on the species epithet only"))
        attempts.append((f'"{_stem(epithet)}"', "matched on a truncated species epithet"))

    for query, why in attempts:
        rows = search(query, cache_dir, fields=TAX_FIELDS, size=25, endpoint="taxonomy")
        # A phage or virus named after its host is never the organism we want.
        rows = [r for r in rows
                if "Viruses" not in r.get("Lineage", "")
                and "phage" not in r["Scientific name"].lower()
                and "virus" not in r["Scientific name"].lower()]
        # Keep names that still carry the epithet, so a loose search cannot
        # drift to an unrelated taxon.
        if epithet and epithet != "sp.":
            rows = [r for r in rows if _stem(epithet) in r["Scientific name"].lower()]
        pool = [r for r in rows if r.get("Rank") == "species"] or rows
        if pool:
            best = pool[0]
            return (best["Taxon Id"], best["Scientific name"],
                    f'table name "{name}" is not a UniProt scientific name; {why}; '
                    f'used {best["Scientific name"]} (taxid {best["Taxon Id"]}) - CHECK THIS')
    return "", "", f'no UniProt taxonomy match for "{name}" - needs a manual search'


# ---------------------------------------------------------------------------
# Entry search
# ---------------------------------------------------------------------------

def find_entries(taxid: str, cache_dir: Path | None) -> list[dict]:
    """Full-length MurA-family entries for a taxon, proteome members first."""
    rows = search(f"(taxonomy_id:{taxid}) AND (ec:2.5.1.7)", cache_dir)
    by_ec = bool(rows)
    if not rows:
        # Some genomes carry MurA without the EC number attached.
        rows = search(
            f"(taxonomy_id:{taxid}) AND "
            f'(protein_name:"UDP-N-acetylglucosamine 1-carboxyvinyltransferase" '
            f"OR gene:murA)", cache_dir)
    rows = [r for r in rows
            if r.get("Length", "").isdigit() and MIN_LEN <= int(r["Length"]) <= MAX_LEN]
    for row in rows:
        row["_by_ec"] = by_ec
    in_proteome = [r for r in rows if r.get("Proteomes")]
    rows = in_proteome or rows
    rows.sort(key=lambda r: (r.get("Reviewed") != "reviewed",
                             -float(r.get("Annotation") or 0)))
    seen, unique = set(), []
    for row in rows:
        sequence = row.get("Sequence", "")
        if sequence and sequence not in seen:
            seen.add(sequence)
            unique.append(row)
    return unique


def explain_no_hit(taxid: str, cache_dir: Path | None) -> str:
    """Say *why* a taxon has no MurA: no data, or a genuine absence.

    Pfam PF00275 (EPSP synthase family) covers both MurA and the
    shikimate-pathway AroA. A proteome holding PF00275 entries that are all
    AroA is evidence that MurA really is missing from what UniProt holds,
    rather than that the search was too narrow. Several Planctomycetota are
    like this, which is interesting in itself given their unusual cell wall.
    """
    any_protein = search(f"(taxonomy_id:{taxid})", cache_dir, fields="accession", size=1)
    pfam = search(f"(taxonomy_id:{taxid}) AND (xref:pfam-PF00275)", cache_dir,
                  fields="accession,protein_name,length", size=20)
    if not any_protein and not pfam:
        return "no protein sequences at all in UniProt for this taxon"
    if not pfam:
        return ("this taxon has UniProt entries but none in the EPSP synthase family "
                "(Pfam PF00275), which MurA belongs to")
    names = "; ".join(sorted({p["Protein names"].split(" (")[0] for p in pfam}))
    return (f"{len(pfam)} PF00275 (EPSP synthase family) entries in this taxon but none "
            f"annotated as MurA - they are: {names}. MurA may be genuinely absent, or "
            "annotated under a name this search did not match")


def strain_match(table_strain: str, organism: str) -> str:
    wanted = (table_strain or "").strip().lower()
    if not wanted:
        return "no strain recorded in the table"
    found = (organism or "").lower()
    if wanted in found or wanted.replace(" ", "") in found.replace(" ", ""):
        return "yes"
    return "no - the table's strain is not in the UniProt organism name"


# ---------------------------------------------------------------------------
# Putting it together
# ---------------------------------------------------------------------------

@dataclass
class Candidate:
    """One UniProt hit proposed for one row of the species table."""

    mura_id: str
    species: str
    status: str = UNVERIFIED
    accession: str = ""
    entry_name: str = ""
    reviewed: str = ""
    protein_name: str = ""
    gene_names: str = ""
    organism: str = ""
    taxid: str = ""
    length: str = ""
    in_reference_proteome: str = ""
    strain_in_table: str = ""
    strain_matches_table: str = ""
    isoform_call: str = ""
    isoform_confidence: str = ""
    pid_mura_saureus: float = 0.0
    pid_murz_saureus: float = 0.0
    pid_mura_ecoli: float = 0.0
    other_copies_same_strain: str = ""
    uniprot_url: str = ""
    sequence: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def found(self) -> bool:
        return bool(self.sequence)

    def as_evidence_row(self) -> dict:
        return {
            "mura_id": self.mura_id,
            "species": self.species,
            "strain_in_table": self.strain_in_table,
            "status": self.status,
            "accession": self.accession,
            "entry_name": self.entry_name,
            "reviewed": self.reviewed,
            "protein_name": self.protein_name,
            "gene_names": self.gene_names,
            "organism": self.organism,
            "taxid": self.taxid,
            "length": self.length,
            "in_reference_proteome": self.in_reference_proteome,
            "strain_matches_table": self.strain_matches_table,
            "isoform_call": self.isoform_call,
            "isoform_confidence": self.isoform_confidence,
            "pid_to_MurA_Saureus_P84058": f"{self.pid_mura_saureus:.1f}" if self.found else "",
            "pid_to_MurZ_Saureus_P65456": f"{self.pid_murz_saureus:.1f}" if self.found else "",
            "pid_to_MurA_Ecoli_P0A749": f"{self.pid_mura_ecoli:.1f}" if self.found else "",
            "other_copies_same_strain": self.other_copies_same_strain,
            "uniprot_url": self.uniprot_url,
            "notes": "; ".join(n for n in self.notes if n),
            "sequence": self.sequence,
        }


def lookup(record: Species, aligner, references: dict[str, str],
           cache_dir: Path | None = None) -> Candidate:
    """Find the best candidate MurA/MurZ entry for one species record."""
    cand = Candidate(mura_id=record.mura_id, species=record.species,
                     strain_in_table=record.strain or "")

    taxid, scientific_name, note = resolve_taxon(record.species, cache_dir)
    if note:
        cand.notes.append(note)
    if not taxid:
        cand.status = "NO HIT - needs a manual search"
        return cand

    hits = find_entries(taxid, cache_dir)
    if not hits:
        cand.status = "NO HIT - needs a manual search"
        cand.taxid, cand.organism = taxid, scientific_name
        cand.notes.append(
            "no full-length MurA entry in UniProt for this taxon (searched EC 2.5.1.7, "
            "protein name and gene murA); " + explain_no_hit(taxid, cache_dir))
        return cand

    # Prefer the strain the table names, then a reviewed entry.
    hits.sort(key=lambda h: (strain_match(record.strain or "", h.get("Organism", "")) != "yes",
                             h.get("Reviewed") != "reviewed"))
    hit = hits[0]
    sequence = hit["Sequence"]
    lineage = hit.get("Taxonomic lineage", "")
    is_firmicute = "Bacillota" in lineage or "Firmicutes" in lineage

    cand.pid_mura_saureus = percent_identity(aligner, sequence, references["MurA_firmicute"])
    cand.pid_murz_saureus = percent_identity(aligner, sequence, references["MurZ_firmicute"])
    cand.pid_mura_ecoli = percent_identity(aligner, sequence, references["MurA_ecoli"])

    if record.is_firmicute is not None and is_firmicute != bool(record.is_firmicute):
        cand.notes.append(
            f"the table says is_firmicute={record.is_firmicute} but the UniProt lineage says "
            f"{'Bacillota' if is_firmicute else 'not Bacillota'} - check")

    if not is_firmicute:
        cand.isoform_call = Isoform.MURA.value
        cand.isoform_confidence = "non-firmicute, a single MurA is expected"
    elif abs(cand.pid_mura_saureus - cand.pid_murz_saureus) < MARGIN:
        cand.isoform_call = Isoform.UNKNOWN.value
        cand.isoform_confidence = "ambiguous"
        cand.notes.append(
            f"within {MARGIN:.0f} points of both S. aureus references "
            f"(MurA {cand.pid_mura_saureus:.1f}%, MurZ {cand.pid_murz_saureus:.1f}%) - "
            "isoform NOT assigned, review by hand")
    else:
        cand.isoform_call = (Isoform.MURA.value
                             if cand.pid_mura_saureus > cand.pid_murz_saureus
                             else Isoform.MURZ.value)
        cand.isoform_confidence = "clear"

    if not hit.get("_by_ec", True):
        cand.notes.append("no EC 2.5.1.7 annotation on this entry; it was found by protein "
                          "or gene name instead - confirm it really is MurA")

    length = int(hit.get("Length") or 0)
    if not TYPICAL_LEN[0] <= length <= TYPICAL_LEN[1]:
        cand.notes.append(f"length {length} aa is outside the usual MurA range (~405-440) - "
                          "could be a partial or atypical entry")

    # Paralog count has to be taken inside one strain's proteome: a species with
    # many sequenced strains yields many distinct sequences that are strain
    # variants of one gene, not paralogs.
    same_strain = [h for h in hits if h.get("Organism (ID)") == hit.get("Organism (ID)")]
    if len(same_strain) > 1:
        cand.notes.append(
            f"{len(same_strain)} distinct MurA-family sequences in this strain's proteome "
            f"({hit.get('Organism')})"
            + (f", but the table has it as {record.isoform.value!r} - check"
               if record.isoform is Isoform.SINGLE else ""))
    elif record.isoform in (Isoform.MURA, Isoform.MURZ) and is_firmicute:
        cand.notes.append(f"the table expects paralog {record.isoform_label or record.isoform.value!r} "
                          "but only one copy was found in this proteome")

    cand.accession = hit["Entry"]
    cand.entry_name = hit.get("Entry Name", "")
    cand.reviewed = ("Swiss-Prot (reviewed)" if hit.get("Reviewed") == "reviewed"
                     else "TrEMBL (unreviewed)")
    cand.protein_name = hit.get("Protein names", "")
    cand.gene_names = hit.get("Gene Names", "")
    cand.organism = hit.get("Organism", scientific_name)
    cand.taxid = hit.get("Organism (ID)", taxid)
    cand.length = hit.get("Length", "")
    cand.in_reference_proteome = "yes" if hit.get("Proteomes") else "no"
    cand.strain_matches_table = strain_match(record.strain or "", hit.get("Organism", ""))
    cand.other_copies_same_strain = ", ".join(h["Entry"] for h in same_strain[1:])
    cand.uniprot_url = f"https://www.uniprot.org/uniprotkb/{cand.accession}/entry"
    cand.sequence = clean_sequence(sequence)
    return cand


def fill_missing(records: list[Species], cache_dir: Path | None = None,
                 limit: int = 0, progress=None) -> list[Candidate]:
    """Look up every record that has no sequence yet. Nothing is overwritten."""
    gaps = [r for r in records if not r.has_sequence]
    if limit:
        gaps = gaps[:limit]
    aligner = make_aligner()
    references = reference_sequences(cache_dir)
    out = []
    for n, record in enumerate(gaps, 1):
        cand = lookup(record, aligner, references, cache_dir)
        out.append(cand)
        if progress:
            progress(n, len(gaps), cand)
    return out


def apply_candidates(records: list[Species], candidates: list[Candidate]) -> list[Species]:
    """Return copies of the records with candidate values filled in.

    A record that already has a sequence is returned untouched. A filled one
    carries the candidate's accession, taxid and sequence, and a note that
    marks it as unverified, so nothing can pass for checked data by accident.
    """
    by_id = {c.mura_id: c for c in candidates if c.found}
    out = []
    for record in records:
        cand = by_id.get(record.mura_id)
        if cand is None or record.has_sequence:
            out.append(record)
            continue
        # 'length' is derived in __post_init__, so it is not an init argument.
        fields = {k: v for k, v in record.__dict__.items() if k != "length"}
        filled = Species(**fields)
        filled.accession = cand.accession
        filled.taxid = int(cand.taxid) if str(cand.taxid).isdigit() else record.taxid
        filled.sequence = cand.sequence
        note = (f"{UNVERIFIED}: sequence and accession from UniProt {cand.accession} "
                f"({cand.reviewed}, {cand.length} aa, {cand.organism}), {cand.uniprot_url}")
        extra = "; ".join(n for n in cand.notes if n)
        filled.notes = "; ".join(x for x in [record.notes, note, extra] if x)
        out.append(filled)
    return out


def write_evidence_csv(candidates: list[Candidate], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=EVIDENCE_COLUMNS)
        writer.writeheader()
        for cand in candidates:
            writer.writerow(cand.as_evidence_row())
