# How this project is laid out, and why

You've written standalone scripts before; this is the same code, just split up
and given a front door. Here's what each piece is and the reason it's separate.

## The folders

```
MurA-AF3/
├── pyproject.toml      # what the project is called and what it needs
├── README.md           # how to run everything, step by step
├── src/mura/           # the code
│   ├── cli.py          #   the `mura` command: parses what you type
│   ├── models.py       #   what a species/sequence record is, and its validation
│   ├── species_table.py#   reading and writing the species CSV
│   ├── db.py           #   the SQLite database and its schema
│   ├── jobs.py         #   stage 1: write AF3 input JSON
│   ├── execute.py      #   stage 2: run AF3 on the HPC (not built yet)
│   └── ingest.py       #   stage 3: read AF3 output back in
├── tests/              # small automatic checks (uv run pytest)
├── docs/               # this file
├── notes/              # your lab notebook for the computational side
└── data/               # your actual data (not in git)
```

## Why a package instead of scripts

A folder of scripts works until two of them need the same thing — here, every
stage needs to know what a species record is and what a job is called. Copying
that into each script means fixing bugs several times and, worse, two scripts
quietly disagreeing about the format.

So the shared knowledge lives in one place (`models.py`, `db.py`, `jobs.py`)
and `cli.py` is a thin layer that turns what you type into a call to it. The
practical effect: `uv run mura make-jobs ...` and `uv run mura ingest ...` can
never disagree about job names, because both read `jobs.job_name()`.

The `src/` layer is a convention that stops Python from accidentally importing
the code from your working folder instead of the installed copy — which is how
you end up with tests that pass locally and fail everywhere else.

## Why one CLI with subcommands

`mura <something>` with `--help` on every level means you don't have to
remember filenames or argument order. `uv run mura --help` lists everything the
project can do, which is also a reminder of the workflow.

## Why SQLite and not a pile of CSVs

With ~300 species × 4 oligomeric states × 5 models you're looking at ~6,000
predictions. CSVs are fine until you want "the best tetramer model for every
firmicute MurZ" — then you're writing a script. In SQLite that's one query, and
the answer is identical every time you ask it.

It's still just a file (`data/mura.db`). You can copy it, email it, open it in
DB Browser for SQLite, or query it from the terminal with `sqlite3`. Nothing is
running in the background, and nothing needs installing.

The schema is in `src/mura/db.py`, with a comment on each column:

* **species** — one row per protein. The `mura_id` is the key everything hangs
  off, so pick it once and leave it.
* **prediction_runs** — one row per *predicted model*, not per job. AF3 gives
  five models per seed, and which one ranks best is itself a result worth
  keeping, so all of them are stored and the best is flagged
  (`is_top_ranked`). The `source` column records whether it came from
  alphafoldserver.com or your own AF3 run, so the two are never silently mixed
  in a comparison.
* **chain_pair_metrics** — AF3's per-chain-pair ipTM and minimum PAE. For a
  tetramer that's a 4×4 grid, which won't fit in one column, so it gets its own
  table. The summary numbers you'll use most (mean and minimum interchain PAE)
  are also copied into `prediction_runs` so simple queries stay simple.
* **best_models** — a view, i.e. a saved query, not a copy of the data. It
  shows the top-ranked model of each job with the species details attached.

## The species table

The master list lives as a CSV so you can edit it in Excel, and gets copied
into the database by `mura import-species`. The CSV is the thing you edit; the
database is built from it and can always be rebuilt. If you re-import, rows are
matched on `mura_id` and updated rather than duplicated.

Validation happens on import, not later: an invalid residue or a duplicated ID
is caught before any compute time is spent on it. Errors are reported all at
once, with line numbers.

The two paralog families go by several names in the literature
(MurA/MurA1/MurAA and MurZ/MurA2/MurA3). The table stores both the normalized
family in `isoform`, so grouping and querying works, and whatever you typed in
`isoform_label`, so nothing is lost.

## Why tests

`uv run pytest` runs a handful of checks in about a second: that isoform names
map correctly, that bad sequences are caught, that a tetramer job really gets
four chain IDs, and that a fake AF3 output folder parses to the right ipTM and
PAE numbers.

They matter most for the parsing code. If AF3's output format shifts, or a
change breaks how interchain PAE is averaged, the test fails immediately —
instead of you noticing months later that a column in the database is wrong.

## Why git and pull requests

Each change arrives as a pull request rather than straight onto `main`, so
there's a readable history of what changed and why, and `main` always works.
You can review it in the browser and click Merge. If a change turns out to be
wrong, it can be reverted on its own without unpicking anything else.

## The Google Sheet converter

`src/mura/sheet.py` reads the "MurA variants" sheet exported as CSV and turns
it into our own species table. It is deliberately written around the sheet as
it actually is, rather than asking you to tidy the sheet first:

* Two header rows, because four predictor columns appear twice (dimer and
  tetramer ipTM) and row 2 says which is which.
* Section rows like *Non-Firmicute — cocci* with nothing but a group name.
  Every row beneath one gets that group as its `clade`.
* The `#` column is only filled for the first paralog of an organism, so it is
  ignored and rows are identified by species plus paralog plus locus tag.
* Paralog labels vary: `MurAA`, `MurA-2`, `MurAA_1`, `Mura`, `Single Copy`,
  `NoName`, `MurA?`, `MurZ (MurA2)`. Separators and copy numbers are stripped,
  a `?` is recorded as `isoform_uncertain` rather than dropped, and a label
  giving two names is accepted only when both names belong to the same family.
  `MurA2/MurA` mixes the two families, so the isoform is left `unknown` and the
  row is flagged — guessing there would quietly put a gene in the wrong group,
  which is exactly the comparison the project is about.
* Rows with no sequence yet are kept. `make-jobs` skips them and says how many.

### Where the IDs come from

The sheet has no ID column, so `mura_id` is generated: a four-letter species
code plus the paralog label, e.g. `BSUB_MurAA`. Two things make that not
unique, and both are handled by appending the locus tag:

* Different organisms can share a code — *Enterococcus faecalis* and
  *E. faecium* both give `EFAE`.
* One organism can have two genes with the same label — *Bacillus
  amyloliquefaciens* has two rows both labelled `MurA`, which become
  `BAMY_MurA_RBAM_033920` and `BAMY_MurA_RBAM_034260`.

Because the IDs come from the sheet's text, re-converting after renaming
something in the sheet would produce different IDs, which would orphan the
predictions already linked to the old ones. That is why the converter writes
`data/species.csv` and the README says to treat that file as the master copy
from then on. If you would rather pick the IDs yourself, edit them in that CSV
once, before any predictions are ingested.

## Keeping the ipTM values already in the sheet

The sheet holds 719 ipTM values you have already collected, from four
predictors. Those go into `prediction_runs` like any other result, with
`metrics_source = 'sheet'` to say that the number was typed in by hand rather
than parsed from AF3's output. It matters because those rows have an ipTM and
nothing else — no pTM, no PAE, no seeds, no structure file — so a comparison
that assumes full metrics would silently mislead. The `missing_predictions`
view only counts results with `metrics_source = 'output_files'`, so sheet
values never make a job look done.

ColabFold and Chai results are recorded as their own `source` values. We don't
parse those tools' output, so those rows will only ever come from the sheet.

## Why the submission is one array job

`src/mura/execute.py` writes a Slurm array rather than ~1,100 separate
submissions. Three reasons:

* One `sbatch` instead of a loop, and one job ID to watch with `squeue`.
* A queued array task starts as soon as a GPU frees up. Separate jobs spend
  most of their life waiting to be scheduled, and a thousand pending jobs is
  also the kind of thing that annoys cluster admins.
* `--max-concurrent` (Slurm's `%` suffix) caps how much of the partition the
  run takes at once, so a screen of this size doesn't monopolise the queue.

Slurm caps array size (`MaxArraySize`, commonly 1,001), so with more
predictions than that, several share a task: `run_af3.py` takes a directory, so
a task simply folds every JSON in its own input folder in sequence. That is
also why walltime is per task, not per prediction — worth watching on the
first run.

`manifest.csv` records which prediction went into which task. Without it, a
single failed task out of several hundred would mean searching the logs to work
out what was lost.

The script is written to the run directory rather than kept as a template in
the repository, so each run carries the exact script that produced it. If you
change a setting, the next run's script shows it; the old one is still there.
