"""The `mura` command line program.

Every command is run from the terminal like this::

    uv run mura <command> [options]

Run ``uv run mura --help`` to see the list, or ``uv run mura <command> --help``
for one command's options.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import db, ingest, jobs, sheet, species_table, uniprot

DEFAULT_DB = Path("data/mura.db")


# --- the commands -----------------------------------------------------------
# Each function below handles one subcommand and returns an exit code
# (0 = success). `args` holds the options the user typed.


def cmd_species_template(args) -> int:
    species_table.write_template(args.output)
    print(f"Wrote a blank species table to {args.output}")
    print("Open it in Excel or a text editor, replace the example row, and save as CSV.")
    return 0


def cmd_init_db(args) -> int:
    conn = db.connect(args.db)
    conn.close()
    print(f"Database ready at {args.db}")
    return 0


def cmd_import_species(args) -> int:
    records = species_table.read_species_csv(args.csv)
    conn = db.connect(args.db)
    n = db.upsert_species(conn, records)
    conn.close()
    print(f"Imported {n} sequences from {args.csv} into {args.db}")
    return 0


def cmd_import_sheet(args) -> int:
    """Convert the MurA variants Google Sheet export into our own table."""
    imported = sheet.read_sheet(args.sheet)

    for line_no, message in imported.errors:
        print(f"  line {line_no}: SKIPPED - {message}", file=sys.stderr)
    for line_no, message in imported.warnings:
        print(f"  line {line_no}: check this - {message}", file=sys.stderr)

    records = imported.records
    print(f"Read {len(records)} rows for "
          f"{len({r.species for r in records})} species from {args.sheet}")
    if imported.errors:
        print(f"  {len(imported.errors)} row(s) skipped (listed above)")
    missing = imported.without_sequence
    if missing:
        print(f"  {len(missing)} row(s) have no sequence yet, kept so they can be filled in")

    sheet.write_species_csv(records, args.output)
    print(f"Wrote the species table to {args.output}")
    print("That CSV is now the master copy: edit it from here on, not the sheet, "
          "because the mura_id values are generated from the sheet's text.")

    if not args.no_db:
        conn = db.connect(args.db)
        db.upsert_species(conn, records)
        n = db.store_sheet_iptm(conn, imported.iptm_values)
        conn.close()
        print(f"Imported them into {args.db}, with {n} ipTM value(s) already in the sheet")
    return 0


def cmd_fill_sequences(args) -> int:
    """Look up candidate sequences from UniProt for rows that have none.

    Writes a filled copy of the table and an evidence file beside it. The input
    is never changed, and nothing it produces is treated as verified.
    """
    records = species_table.read_species_csv(args.csv)
    gaps = [r for r in records if not r.has_sequence]
    print(f"{len(records)} rows, {len(gaps)} with no sequence yet")
    if not gaps:
        print("Nothing to look up.")
        return 0

    def progress(n, total, cand):
        if cand.found:
            detail = f"{cand.accession} ({cand.length} aa, {cand.reviewed})"
        else:
            detail = cand.status
        print(f"  [{n}/{total}] {cand.species}: {detail}", file=sys.stderr)

    candidates = uniprot.fill_missing(records, cache_dir=args.cache_dir,
                                      limit=args.limit, progress=progress)
    found = [c for c in candidates if c.found]
    filled = uniprot.apply_candidates(records, candidates)
    sheet.write_species_csv(filled, args.output)
    uniprot.write_evidence_csv(candidates, args.evidence)

    print(f"\nFound a candidate for {len(found)} of {len(candidates)} rows")
    print(f"Wrote the filled table to {args.output}")
    print(f"Wrote the evidence for every candidate to {args.evidence}")
    flagged = [c for c in found if c.notes]
    if flagged:
        print(f"\n{len(flagged)} candidate(s) need your eye before use:")
        for cand in flagged:
            print(f"  {cand.species} -> {cand.accession}: {'; '.join(cand.notes)}")
    for cand in candidates:
        if not cand.found:
            print(f"  {cand.species}: {'; '.join(cand.notes) or cand.status}")
    print("\nEvery filled row is marked CANDIDATE - UNVERIFIED in its notes column. "
          "Check them against the UniProt links before folding anything.")
    return 0


def cmd_make_jobs(args) -> int:
    records = species_table.read_species_csv(args.csv)
    written = jobs.write_jobs(records, args.output, copies=args.copies, seeds=args.seeds)
    skipped = [r.mura_id for r in records if not r.has_sequence]
    print(f"Wrote {len(written)} AF3 input files to {args.output}")
    if skipped:
        print(f"Skipped {len(skipped)} entries with no sequence yet, e.g. "
              f"{', '.join(skipped[:3])}")
    print("Each file is one job: upload it to alphafoldserver.com, or pass it to AF3.")
    return 0


def cmd_ingest(args) -> int:
    results = ingest.collect_results(args.results_dir, args.source)
    if not results:
        print(f"No AF3 results found under {args.results_dir}", file=sys.stderr)
        return 1
    conn = db.connect(args.db)
    n = ingest.store_results(conn, results)
    unlinked = [r.job_name for r in results if ingest.link_to_species(conn, r) is None]
    conn.close()
    print(f"Stored {n} predicted models in {args.db}")
    if unlinked:
        print(
            f"Note: {len(set(unlinked))} job name(s) did not match any mura_id in the "
            f"species table, so they are not linked to a species yet: "
            f"{', '.join(sorted(set(unlinked))[:5])}"
        )
    return 0


def cmd_report(args) -> int:
    """Print the best model of each job as a table (or CSV with --csv)."""
    conn = db.connect(args.db)
    rows = conn.execute(
        "SELECT * FROM best_models ORDER BY species, isoform, copies"
    ).fetchall()
    conn.close()
    if not rows:
        print("No results in the database yet. Run 'mura ingest' first.")
        return 0
    headers = rows[0].keys()
    if args.csv:
        import csv

        writer = csv.writer(sys.stdout)
        writer.writerow(headers)
        writer.writerows([list(r) for r in rows])
    else:
        print("\t".join(headers))
        for r in rows:
            print("\t".join("" if v is None else str(v) for v in r))
    return 0


def cmd_submit(args) -> int:
    job_files = sorted(args.jobs_dir.glob("*.json"))
    ingest_dir = args.output
    try:
        from .execute import submit_jobs

        submit_jobs(job_files, ingest_dir)
    except NotImplementedError as exc:
        print(f"{exc}", file=sys.stderr)
        return 1
    return 0


# --- wiring up the command line ----------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mura",
        description="AF3 analysis of MurA/MurZ multimerization across bacteria.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    def add_db_option(p):
        p.add_argument("--db", type=Path, default=DEFAULT_DB,
                       help=f"SQLite database file (default: {DEFAULT_DB})")

    p = sub.add_parser("species-template", help="write a blank species CSV to fill in")
    p.add_argument("output", type=Path, nargs="?", default=Path("data/species.csv"))
    p.set_defaults(func=cmd_species_template)

    p = sub.add_parser("init-db", help="create the SQLite database file")
    add_db_option(p)
    p.set_defaults(func=cmd_init_db)

    p = sub.add_parser("import-species", help="load a species CSV into the database")
    p.add_argument("csv", type=Path, help="the species CSV file")
    add_db_option(p)
    p.set_defaults(func=cmd_import_species)

    p = sub.add_parser(
        "import-sheet",
        help="convert the MurA variants Google Sheet export into a species CSV",
    )
    p.add_argument("sheet", type=Path, help="the sheet exported as CSV")
    p.add_argument("-o", "--output", type=Path, default=Path("data/species.csv"),
                   help="where to write our own species CSV (default: data/species.csv)")
    p.add_argument("--no-db", action="store_true",
                   help="only write the CSV, don't touch the database")
    add_db_option(p)
    p.set_defaults(func=cmd_import_sheet)

    p = sub.add_parser(
        "fill-sequences",
        help="look up candidate MurA/MurZ sequences in UniProt for rows with none",
    )
    p.add_argument("csv", type=Path, nargs="?", default=Path("data/species.csv"),
                   help="the species CSV file (default: data/species.csv)")
    p.add_argument("-o", "--output", type=Path,
                   default=Path("data/species_with_candidates.csv"),
                   help="where to write the filled copy "
                        "(default: data/species_with_candidates.csv). The input is "
                        "never changed.")
    p.add_argument("--evidence", type=Path,
                   default=Path("data/uniprot_candidates.csv"),
                   help="where to write the evidence for every candidate "
                        "(default: data/uniprot_candidates.csv)")
    p.add_argument("--cache-dir", type=Path, default=Path("data/.uniprot-cache"),
                   help="cache UniProt responses here so a rerun is quick and "
                        "gives the same answer (default: data/.uniprot-cache)")
    p.add_argument("--limit", type=int, default=0,
                   help="only look up the first N rows, for a quick test")
    p.set_defaults(func=cmd_fill_sequences)

    p = sub.add_parser("make-jobs", help="write AF3 input JSON files from a species CSV")
    p.add_argument("csv", type=Path, help="the species CSV file")
    p.add_argument("-o", "--output", type=Path, default=Path("data/jobs"),
                   help="folder to write the JSON files into (default: data/jobs)")
    p.add_argument("--copies", type=int, nargs="+", default=list(jobs.DEFAULT_COPIES),
                   help="oligomeric states to predict (default: 1 2 3 4)")
    p.add_argument("--seeds", type=int, nargs="+", default=list(jobs.DEFAULT_SEEDS),
                   help="AF3 model seeds (default: 1)")
    p.set_defaults(func=cmd_make_jobs)

    p = sub.add_parser("submit", help="submit AF3 jobs to the HPC (not built yet)")
    p.add_argument("jobs_dir", type=Path, default=Path("data/jobs"), nargs="?")
    p.add_argument("-o", "--output", type=Path, default=Path("data/af3_results"))
    p.set_defaults(func=cmd_submit)

    p = sub.add_parser("ingest", help="read AF3 result folders into the database")
    p.add_argument("results_dir", type=Path,
                   help="folder containing one subfolder per AF3 job")
    p.add_argument("--source", choices=["af_server", "local_af3"], required=True,
                   help="af_server for alphafoldserver.com downloads, "
                        "local_af3 for AF3 run locally or on the HPC")
    add_db_option(p)
    p.set_defaults(func=cmd_ingest)

    p = sub.add_parser("report", help="print the best model per job")
    p.add_argument("--csv", action="store_true", help="print as CSV instead of a table")
    add_db_option(p)
    p.set_defaults(func=cmd_report)

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, FileNotFoundError) as exc:
        # Show a plain message rather than a Python traceback.
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    except BrokenPipeError:
        # Happens when output is piped into something that stops reading,
        # e.g. `mura report | head`. Not an error worth a traceback.
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
