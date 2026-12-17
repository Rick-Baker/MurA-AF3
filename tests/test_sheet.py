"""Tests for reading the MurA variants Google Sheet export.

The CSV built below has the same shape as the real export: two header rows,
section headings, two paralogs of one organism, awkward paralog labels, a row
with no sequence, and ipTM values from two predictors.
"""

import textwrap

import pytest

from mura import db, sheet
from mura.models import Isoform, parse_isoform

SHEET = textwrap.dedent("""\
    #,Species,Phylum,Source Status,Common lab/reference strain,Firmicute?,Morphology,Paralog Designation,Locus Tag / Identifier,UniProt Accession ID,Sequence,AF3 server,AF3 server,AF3 Longleaf,AF3 Longleaf,PDB files,Has a tetramer PDB?,Has a monomer PDB?
    ,,,,,,,,,,,Dimer ipTM,Tetramer ipTM,Dimer ipTM,Tetramer ipTM,,,
    Firmicute/Bacillota — rods,,,,,,,,,,,,,,,,,
    1,Bacillus subtilis,Bacillota,Original,168,Yes,Rod,MurAA,BSU36760,P70965,MEKIIVRGGQK,0.69,0.87,0.72,0.88,3R38,No,Yes
    ,Bacillus subtilis,Bacillota,Original,168,Yes,Rod,MurAB,BSU37100,P19670,MEKLNIAGGDS,0.47,0.87,,,,,
    Non-Firmicute — cocci,,,,,,,,,,,,,,,,,
    2,Neisseria gonorrhoeae,Pseudomonadota,Additional candidate,FA 1090,No,Diplococcus,Single Copy,NGO_1479,Q5F7D8,MDKFIIEGGHA,0.31,0.62,,,,,
    3,Mystery bug,,Additional candidate,,No,Rod,MurA?,MB_0001,,,,,,,,
    """)


@pytest.fixture
def sheet_csv(tmp_path):
    path = tmp_path / "MurA variants - Overview.csv"
    path.write_text(SHEET)
    return path


def test_species_code():
    assert sheet.species_code("Bacillus subtilis") == "BSUB"
    assert sheet.species_code("Synechocystis sp. PCC 6803") == "SSP"
    # Both Enterococcus species give the same code, which is why IDs fall back
    # to the locus tag.
    assert sheet.species_code("Enterococcus faecalis") == "EFAE"
    assert sheet.species_code("Enterococcus faecium") == "EFAE"


def test_isoform_labels_from_the_real_sheet():
    assert parse_isoform("Single Copy").family is Isoform.SINGLE
    assert parse_isoform("MurAA_1").family is Isoform.MURA   # copy number stripped
    assert parse_isoform("MurA-2").family is Isoform.MURZ    # MurA2 with a hyphen
    assert parse_isoform("Mura").family is Isoform.MURA      # casing
    assert parse_isoform("NoName").family is Isoform.UNKNOWN
    uncertain = parse_isoform("MurA?")
    assert uncertain.family is Isoform.MURA and uncertain.uncertain is True
    # 'MurZ (MurA2)' is two names for one gene, and they agree.
    assert parse_isoform("MurZ (MurA2)").family is Isoform.MURZ
    # 'MurA2/MurA' does not agree: flagged rather than guessed.
    conflicting = parse_isoform("MurA2/MurA")
    assert conflicting.family is Isoform.UNKNOWN
    assert "mixes families" in conflicting.conflict


def test_read_sheet_records(sheet_csv):
    result = sheet.read_sheet(sheet_csv)
    assert result.errors == []
    assert [r.mura_id for r in result.records] == [
        "BSUB_MurAA", "BSUB_MurAB", "NGON_MurA", "MBUG_MurA",
    ]

    murAA, murAB, ngon, mystery = result.records
    # Section headings become the clade; they are not read as data rows.
    assert murAA.clade == "Firmicute/Bacillota — rods"
    assert ngon.clade == "Non-Firmicute — cocci"
    assert murAA.isoform is Isoform.MURA and murAA.isoform_label == "MurAA"
    assert murAB.isoform is Isoform.MURZ
    assert murAA.is_firmicute == 1 and ngon.is_firmicute == 0
    assert murAA.strain == "168" and murAA.locus_tag == "BSU36760"
    assert murAA.pdb_files == "3R38"
    # 'Single Copy' is its own group, and the ID just says MurA.
    assert ngon.isoform is Isoform.SINGLE and ngon.isoform_label == "Single Copy"
    # A row with no sequence is kept so the sequence can be filled in later.
    assert mystery.sequence == "" and mystery.has_sequence is False
    assert mystery.isoform_uncertain == 1
    assert result.without_sequence == [mystery]


def test_read_sheet_iptm_values(sheet_csv):
    result = sheet.read_sheet(sheet_csv)
    values = {(v.mura_id, v.source, v.copies): v.iptm for v in result.iptm_values}
    assert values[("BSUB_MurAA", "af_server", 2)] == 0.69
    assert values[("BSUB_MurAA", "af_server", 4)] == 0.87
    assert values[("BSUB_MurAA", "local_af3", 4)] == 0.88   # the Longleaf columns
    assert ("BSUB_MurAB", "local_af3", 2) not in values      # blank cell, not stored
    assert len(result.iptm_values) == 2 + 4 + 1 * 2  # see the CSV above


def test_sheet_iptm_goes_into_the_database_and_is_marked_as_such(tmp_path, sheet_csv):
    result = sheet.read_sheet(sheet_csv)
    conn = db.connect(tmp_path / "mura.db")
    db.upsert_species(conn, result.records)
    db.store_sheet_iptm(conn, result.iptm_values)
    # Re-importing updates rather than duplicating.
    db.store_sheet_iptm(conn, result.iptm_values)

    rows = conn.execute(
        "SELECT metrics_source, count(*) FROM prediction_runs GROUP BY 1"
    ).fetchall()
    assert [tuple(r) for r in rows] == [("sheet", len(result.iptm_values))]

    row = conn.execute(
        "SELECT * FROM best_models WHERE mura_id = 'BSUB_MurAA' AND copies = 4 "
        "AND source = 'af_server'"
    ).fetchone()
    assert row["iptm"] == 0.87
    assert row["species"] == "Bacillus subtilis"
    assert row["metrics_source"] == "sheet"   # not a prediction we parsed
    assert row["ptm"] is None                 # the sheet only has ipTM
    conn.close()


def test_write_species_csv_round_trips(tmp_path, sheet_csv):
    from mura.species_table import read_species_csv

    result = sheet.read_sheet(sheet_csv)
    out = tmp_path / "species.csv"
    sheet.write_species_csv(result.records, out)
    again = read_species_csv(out)
    assert [r.mura_id for r in again] == [r.mura_id for r in result.records]
    assert [r.isoform for r in again] == [r.isoform for r in result.records]
    assert again[0].sequence == result.records[0].sequence


def test_a_sheet_with_the_wrong_columns_is_rejected(tmp_path):
    path = tmp_path / "wrong.csv"
    path.write_text("Name,Notes\na,b\nc,d\n")
    with pytest.raises(ValueError, match="does not look like the MurA variants sheet"):
        sheet.read_sheet(path)
