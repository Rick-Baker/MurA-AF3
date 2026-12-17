"""Checks for the UniProt candidate lookup.

Nothing here touches the network: the parts that talk to UniProt are replaced
with canned rows, so the tests are fast and give the same answer offline.
"""

from __future__ import annotations

import csv

import pytest

from mura import uniprot
from mura.models import Isoform, Species


# --- name and strain handling ----------------------------------------------

def test_stem_tolerates_a_latin_gender_change():
    # Planctomyces limnophilus was renamed Planctopirus limnophila, so the
    # stem has to drop the ending for the epithet filter to still match.
    assert uniprot._stem("limnophilus") == "limnophil"
    # Short epithets are left whole, so they cannot match half the database.
    assert uniprot._stem("acnes") == "acnes"


@pytest.mark.parametrize("table_strain, organism, expected", [
    ("PB90-1", "Opitutus terrae (strain DSM 11246 / PB90-1)", "yes"),
    ("ATCC 14579", "Bacillus cereus (strain ATCC14579)", "yes"),  # spacing differs
    ("", "Anything at all", "no strain recorded in the table"),
])
def test_strain_match(table_strain, organism, expected):
    assert uniprot.strain_match(table_strain, organism) == expected


def test_strain_mismatch_is_reported_not_hidden():
    answer = uniprot.strain_match("NCTC 8325", "Staphylococcus aureus (strain Mu50)")
    assert answer.startswith("no -")


# --- identity scoring -------------------------------------------------------

def test_percent_identity_is_100_for_the_same_sequence():
    aligner = uniprot.make_aligner()
    seq = "MEKIIVRGGQKLNGTVKVEGAKNAVLPVIAASLLASEEKSVICDVPTLSDVYTINEVLRHL"
    assert uniprot.percent_identity(aligner, seq, seq) == pytest.approx(100.0)


def test_percent_identity_is_scored_over_the_longer_sequence():
    """A short fragment of a long protein must not score as a full match.

    Otherwise a 50-residue partial entry would look identical to the reference
    and sail through as a candidate.
    """
    aligner = uniprot.make_aligner()
    full = "MEKIIVRGGQKLNGTVKVEGAKNAVLPVIAASLLASEEKSVICDVPTLSDVYTINEVLRHL"
    half = full[:30]
    score = uniprot.percent_identity(aligner, full, half)
    assert 40 < score < 60


# --- the candidate record ---------------------------------------------------

def _species(mura_id="TEST_MurA", sequence="", **kwargs) -> Species:
    return Species(mura_id=mura_id, species="Testus exampleii",
                   sequence=sequence, **kwargs)


def test_apply_candidates_never_overwrites_a_sequence_that_is_already_there():
    existing = "MEKIIVRGGQKLNGTVKVEGAKNAVLPVIAASLL"
    record = _species(sequence=existing, accession="P00001")
    cand = uniprot.Candidate(mura_id=record.mura_id, species=record.species,
                             accession="X99999", sequence="MMMMMMMMMM")

    filled = uniprot.apply_candidates([record], [cand])

    assert filled[0].sequence == existing
    assert filled[0].accession == "P00001"


def test_apply_candidates_fills_a_gap_and_marks_it_unverified():
    record = _species(taxid=None)
    cand = uniprot.Candidate(
        mura_id=record.mura_id, species=record.species, accession="X99999",
        reviewed="TrEMBL (unreviewed)", length="421", organism="Testus exampleii",
        taxid="12345", sequence="MEKIIVRGGQKLNGTVKVEGAKNAVLPVIAASLL",
        uniprot_url="https://www.uniprot.org/uniprotkb/X99999/entry",
        notes=["2 distinct MurA-family sequences in this strain's proteome"],
    )

    filled = uniprot.apply_candidates([record], [cand])[0]

    assert filled.sequence == cand.sequence
    assert filled.accession == "X99999"
    assert filled.taxid == 12345
    assert uniprot.UNVERIFIED in filled.notes
    assert "X99999" in filled.notes
    assert "uniprot.org" in filled.notes
    # The reviewer has to see the caveat, not just the sequence.
    assert "2 distinct MurA-family sequences" in filled.notes


def test_a_row_with_no_hit_fills_nothing():
    record = _species()
    cand = uniprot.Candidate(mura_id=record.mura_id, species=record.species,
                             status="NO HIT - needs a manual search",
                             notes=["no UniProt taxonomy match"])
    assert cand.found is False
    filled = uniprot.apply_candidates([record], [cand])[0]
    assert filled.sequence == ""
    assert filled.accession == ""


def test_evidence_csv_records_every_row_including_the_misses(tmp_path):
    hit = uniprot.Candidate(mura_id="A_MurA", species="Aaa aaa", accession="X1",
                            sequence="MEKIIVRGG", length="9")
    miss = uniprot.Candidate(mura_id="B_MurA", species="Bbb bbb",
                             status="NO HIT - needs a manual search",
                             notes=["nothing in UniProt"])
    path = tmp_path / "evidence.csv"

    uniprot.write_evidence_csv([hit, miss], path)

    rows = list(csv.DictReader(path.open()))
    assert [r["mura_id"] for r in rows] == ["A_MurA", "B_MurA"]
    assert rows[0]["status"] == uniprot.UNVERIFIED
    assert rows[0]["uniprot_url"] == ""  # not set on this stub, so it stays blank
    assert rows[1]["status"].startswith("NO HIT")
    assert rows[1]["notes"] == "nothing in UniProt"
    # A miss must not carry identity scores that look like real measurements.
    assert rows[1]["pid_to_MurA_Ecoli_P0A749"] == ""


# --- the lookup itself, with UniProt replaced by canned rows ----------------

REFERENCES = {
    "MurA_firmicute": "MEKIIVRGGQKLNGTVKVEGAKNAVLPVIAASLLASEEKSVICDVPTLSDVYTINEVLRHL",
    "MurZ_firmicute": "MWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW",
    "MurA_ecoli": "MEKIIVRGGQKLNGTVKVEGAKNAVLPVIAASLLASEEKSVICDVPTLSDVYTINEVLRHL",
}


def _canned_hit(sequence, lineage, organism_id="1", **extra):
    row = {
        "Entry": "X99999", "Entry Name": "X99999_TESTUS", "Reviewed": "unreviewed",
        "Protein names": "UDP-N-acetylglucosamine 1-carboxyvinyltransferase (EC 2.5.1.7)",
        "Gene Names": "murA", "Organism": "Testus exampleii (strain TEST-1)",
        "Organism (ID)": organism_id, "Length": str(len(sequence)),
        "Sequence": sequence, "Proteomes": "UP000000001: Chromosome",
        "Taxonomic lineage": lineage, "Annotation": "3.0", "_by_ec": True,
    }
    row.update(extra)
    return row


def test_lookup_calls_a_firmicute_isoform_by_similarity(monkeypatch):
    """A firmicute hit closer to the MurA reference is called MurA."""
    hit = _canned_hit(REFERENCES["MurA_firmicute"],
                      "Bacteria (domain), Bacillota (phylum), Bacilli (class)")
    monkeypatch.setattr(uniprot, "resolve_taxon",
                        lambda *a, **k: ("1280", "Testus exampleii", ""))
    monkeypatch.setattr(uniprot, "find_entries", lambda *a, **k: [hit])

    cand = uniprot.lookup(_species(), uniprot.make_aligner(), REFERENCES)

    assert cand.isoform_call == Isoform.MURA.value
    assert cand.isoform_confidence == "clear"
    assert cand.pid_mura_saureus > cand.pid_murz_saureus
    assert cand.status == uniprot.UNVERIFIED


def test_lookup_refuses_to_guess_an_ambiguous_firmicute_isoform(monkeypatch):
    """Equally close to both references means no isoform is assigned."""
    halfway = REFERENCES["MurA_firmicute"][:30] + REFERENCES["MurZ_firmicute"][30:]
    hit = _canned_hit(halfway, "Bacteria (domain), Bacillota (phylum)")
    monkeypatch.setattr(uniprot, "resolve_taxon",
                        lambda *a, **k: ("1280", "Testus exampleii", ""))
    monkeypatch.setattr(uniprot, "find_entries", lambda *a, **k: [hit])

    cand = uniprot.lookup(_species(), uniprot.make_aligner(), REFERENCES)

    assert cand.isoform_call == Isoform.UNKNOWN.value
    assert cand.isoform_confidence == "ambiguous"
    assert any("review by hand" in n for n in cand.notes)


def test_lookup_counts_paralogs_within_one_strain_not_across_the_species(monkeypatch):
    """Two strains of one species are not two paralogs.

    UniProt returns an entry per sequenced strain, so counting distinct
    sequences across a species would call almost everything a paralog.
    """
    seq_a = REFERENCES["MurA_firmicute"]
    seq_b = REFERENCES["MurZ_firmicute"]
    lineage = "Bacteria (domain), Pseudomonadota (phylum)"
    other_strain = _canned_hit(seq_b, lineage, organism_id="999", Entry="Y88888")
    monkeypatch.setattr(uniprot, "resolve_taxon",
                        lambda *a, **k: ("1", "Testus exampleii", ""))
    monkeypatch.setattr(uniprot, "find_entries",
                        lambda *a, **k: [_canned_hit(seq_a, lineage), other_strain])

    cand = uniprot.lookup(_species(isoform="Single Copy"),
                          uniprot.make_aligner(), REFERENCES)

    assert cand.other_copies_same_strain == ""
    assert not any("distinct MurA-family sequences" in n for n in cand.notes)


def test_lookup_flags_a_second_copy_in_the_same_proteome(monkeypatch):
    seq_a = REFERENCES["MurA_firmicute"]
    seq_b = REFERENCES["MurZ_firmicute"]
    lineage = "Bacteria (domain), Pseudomonadota (phylum)"
    same_strain = _canned_hit(seq_b, lineage, organism_id="1", Entry="Y88888")
    monkeypatch.setattr(uniprot, "resolve_taxon",
                        lambda *a, **k: ("1", "Testus exampleii", ""))
    monkeypatch.setattr(uniprot, "find_entries",
                        lambda *a, **k: [_canned_hit(seq_a, lineage), same_strain])

    cand = uniprot.lookup(_species(isoform="Single Copy"),
                          uniprot.make_aligner(), REFERENCES)

    assert cand.other_copies_same_strain == "Y88888"
    assert any("but the table has it as 'single'" in n for n in cand.notes)


def test_lookup_passes_on_the_taxonomy_warning(monkeypatch):
    """A renamed organism must arrive with its CHECK THIS note attached."""
    lineage = "Bacteria (domain), Pseudomonadota (phylum)"
    monkeypatch.setattr(
        uniprot, "resolve_taxon",
        lambda *a, **k: ("1063", "Cereibacter sphaeroides",
                         'table name "Rhodobacter sphaeroides" is not a UniProt '
                         "scientific name; used Cereibacter sphaeroides - CHECK THIS"))
    monkeypatch.setattr(uniprot, "find_entries",
                        lambda *a, **k: [_canned_hit(REFERENCES["MurA_ecoli"], lineage)])

    cand = uniprot.lookup(_species(), uniprot.make_aligner(), REFERENCES)

    assert any("CHECK THIS" in n for n in cand.notes)
