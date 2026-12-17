"""Tests for the species table: isoform names, sequence cleaning, CSV reading.

Run them all with:   uv run pytest
"""

import pytest

from mura.models import Isoform, Species, clean_sequence, normalize_isoform
from mura.species_table import read_species_csv, write_template

SEQ = "MDKIVIKGGNKLTGEVKVEGAKNAVLPILTASLL"


def test_isoform_aliases_map_to_two_families():
    for name in ["MurA", "MurA1", "MurAA", "mura1"]:
        assert normalize_isoform(name) is Isoform.MURA
    for name in ["MurZ", "MurA2", "MurA3", "murz"]:
        assert normalize_isoform(name) is Isoform.MURZ
    assert normalize_isoform("") is Isoform.UNKNOWN


def test_unknown_isoform_name_is_rejected():
    with pytest.raises(ValueError, match="Unrecognised isoform"):
        normalize_isoform("MurB")


def test_clean_sequence_strips_whitespace_case_and_stop_codon():
    assert clean_sequence(" mdki vikg\nGNK* ") == "MDKIVIKGGNK"


def test_clean_sequence_rejects_non_amino_acids():
    with pytest.raises(ValueError, match="invalid characters"):
        clean_sequence("MDKI123")


def test_species_keeps_original_label_and_computes_length():
    rec = Species(mura_id="BSUB_MurAA", species="Bacillus subtilis",
                  sequence=SEQ, isoform="MurAA")
    assert rec.isoform is Isoform.MURA
    assert rec.isoform_label == "MurAA"   # original name is not lost
    assert rec.length == len(SEQ)


def test_species_rejects_bad_id():
    with pytest.raises(ValueError, match="mura_id"):
        Species(mura_id="S. aureus MurA", species="Staphylococcus aureus", sequence=SEQ)


def test_read_species_csv_reads_the_template(tmp_path):
    path = tmp_path / "species.csv"
    write_template(path)
    records = read_species_csv(path)
    assert len(records) == 1
    assert records[0].mura_id == "SAUR_MurA"
    assert records[0].isoform is Isoform.MURA


def test_read_species_csv_reports_every_bad_row_at_once(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text(
        "mura_id,species,isoform,sequence\n"
        f"GOOD_MurA,Escherichia coli,MurA,{SEQ}\n"
        f"GOOD_MurA,Escherichia coli,MurA,{SEQ}\n"     # duplicate ID
        "BAD_One,Bacillus subtilis,MurA,MDKI123\n"      # bad sequence
        f"BAD_Two,Listeria monocytogenes,MurQ,{SEQ}\n"  # bad isoform
    )
    with pytest.raises(ValueError) as exc:
        read_species_csv(path)
    message = str(exc.value)
    assert "3 problem(s)" in message
    assert "duplicate mura_id" in message
    assert "line 4" in message  # the bad sequence, with its line number
