# MurA-AF3

Tools for running AlphaFold 3 predictions of **MurA / MurZ oligomerization**
across bacteria, and collecting all the results in one database.

Background: *S. aureus* MurA behaves as a high-molecular-weight oligomer
(~300 kDa+ by gel filtration and mass photometry) while its firmicute-specific
paralog MurZ is a monomer; AF3 predicts tetramers with good ipTM. The aim is to
run the same analysis over ~300 bacterial species from across the clades and
see how oligomerization maps onto phylogeny and isoform.

Nothing here runs AF3 yet (see [Status](#status)). What works today is the
bookkeeping: the species table, the job input files, the database, and reading
AF3 results back in.

---

## 1. One-time setup

You need [uv](https://docs.astral.sh/uv/), which installs Python and the
project's dependencies for you. Install it once:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Then get the code and set it up:

```bash
git clone https://github.com/Rick-Baker/MurA-AF3.git
cd MurA-AF3
uv sync          # creates .venv/ and installs everything. Takes a minute.
```

`uv sync` is the only install step. You never have to activate anything: put
`uv run` in front of a command and uv uses the project's own Python.

Check it works:

```bash
uv run mura --help
```

## 2. The workflow, step by step

Each command prints what it did. Nothing overwrites your data silently.

### Step 1 — bring in your species list

Export the Overview tab of your "MurA variants" Google Sheet
(File → Download → Comma-separated values), then:

```bash
uv run mura import-sheet "MurA variants - Overview.csv"
```

That reads the sheet as it is — two header rows, the section headings like
*Non-Firmicute — cocci*, both paralogs of an organism, and the ipTM values you
already have from the AF3 server, Longleaf, ColabFold and Chai — and writes
`data/species.csv` plus the database. Nothing is thrown away: rows with no
sequence yet are kept so they can be filled in, and the existing ipTM numbers
are stored as results, marked as coming from the sheet rather than from parsed
output files.

Anything that needs your eye is printed with its line number, for example a
paralog label like `MurA2/MurA` where the two names belong to different
families. Those rows are kept with the isoform left as `unknown` rather than
guessed.

**After this, `data/species.csv` is the master copy — edit that, not the
sheet.** The `mura_id` values are generated from the sheet's text, so renaming
a species or a paralog there would change its ID, and IDs are what every
prediction is linked to.

To start from scratch instead of from the sheet:

```bash
uv run mura species-template data/species.csv
```

This writes a CSV with the right column headings and one example row. Open it
in Excel (or any editor), delete the example, and fill in your species. The
columns are explained in `src/mura/models.py` and in
[docs/layout.md](docs/layout.md#the-species-table).

The important one is **`mura_id`**: a short stable name you pick, like
`SAUR_MurA` or `BSUB_MurAA`. Everything else is linked to it, so once a protein
has an ID, don't change it.

The `isoform` column accepts any of the names used in the literature
(`MurA`, `MurA1`, `MurAA`, `MurZ`, `MurA2`, `MurA3`) and files each one into
the right family while remembering what you typed.

### Step 2 — fill in the sequences you don't have yet

108 of the 486 rows in the sheet have no sequence or accession. To look them
up in UniProt:

```bash
uv run mura fill-sequences data/species.csv
```

This writes `data/species_with_candidates.csv` (your table, with the gaps
filled) and `data/uniprot_candidates.csv` (the evidence for each one:
accession, protein and gene name, organism and taxid, length, Swiss-Prot or
TrEMBL, and a link to the entry). **Your input file is never changed, and a
row that already has a sequence is never touched.**

Everything it adds is a candidate. Each filled row says
`CANDIDATE - UNVERIFIED` in its notes column, with the accession and the
UniProt link, so nothing can pass for checked data by accident. The command
prints the ones that need your eye — a renamed organism, a strain that doesn't
match, an unusual length, or a second copy where the table expects one gene.
Check those against the links, then move the rows you're happy with into
`data/species.csv` and drop the `CANDIDATE - UNVERIFIED` note.

Why the isoform is decided by alignment and not by the gene name: `murZ` is
also a historical synonym of *murA* in *E. coli* and others, and most
unreviewed entries label both firmicute paralogs simply `murA`. So each hit is
scored by percent identity against *S. aureus* N315 MurA1 (P84058), *S. aureus*
N315 MurA2/MurZ (P65456) and *E. coli* K-12 MurA (P0A749). A firmicute hit is
called MurA or MurZ only when one reference wins clearly; otherwise the isoform
is left `unknown` and both scores are reported, rather than guessed.

Responses are cached under `data/.uniprot-cache`, so re-running is quick and
gives the same answer. Delete that folder to fetch everything fresh.

### Step 3 — load edits back into the database

`import-sheet` already did this once. Whenever you edit `data/species.csv`
afterwards, load it again:

```bash
uv run mura import-species data/species.csv
```

Rows are matched on `mura_id` and updated, not duplicated, so this is safe to
re-run. If a sequence has a typo or an ID is duplicated, you get one message
listing every problem with its line number, and nothing is imported until it's
fixed.

### Step 4 — write the AF3 input files

```bash
uv run mura make-jobs data/species.csv -o data/jobs
```

This writes one JSON file per species per oligomeric state — monomer, dimer,
trimer and tetramer by default — named like `SAUR_MurA_x4.json`. To test only
monomer and tetramer:

```bash
uv run mura make-jobs data/species.csv -o data/jobs --copies 1 4
```

These files work both ways:

* **alphafoldserver.com** — upload the JSON on the site.
* **Local / HPC AF3** — pass it as `--json_path`.

Keep the `<mura_id>_x<copies>` job names: that's how results get linked back
to the right species automatically.

### Step 5 — run the predictions

Still manual for now. `uv run mura submit` exists but stops with a message
saying what we need to know about your HPC first.

### Step 6 — read the results back in

For jobs you ran on alphafoldserver.com, unzip each download into its own
folder under `data/server_results/`, then:

```bash
uv run mura ingest data/server_results --source af_server
```

For AF3 run locally or on the cluster:

```bash
uv run mura ingest data/af3_results --source local_af3
```

This reads the confidence JSON files (ipTM, pTM, ranking score, the chain-pair
ipTM and PAE matrices, clash flag) and stores every predicted model. Running
it again on the same folder updates the rows instead of duplicating them, so
it's safe to re-run whenever you download more.

### Step 7 — look at what you have

```bash
uv run mura report                 # a table of the best model per job
uv run mura report --csv > summary.csv
```

For anything more specific, query the database directly:

```bash
sqlite3 data/mura.db "SELECT species, isoform, copies, iptm FROM best_models
                      WHERE isoform = 'MurZ' AND copies = 4
                      ORDER BY iptm DESC;"
```

Two views are there to save you writing joins: `best_models` (the top-ranked
model of each job, with the species details attached) and
`missing_predictions` (every species and copy number with no parsed AF3 result
yet — i.e. what's left to run).

```bash
sqlite3 data/mura.db "SELECT count(*) FROM missing_predictions;"
```

## 3. Running the tests

```bash
uv run pytest
```

The tests cover the species table validation and the AF3 output parsing, using
small fake AF3 files. Run them after changing anything — it takes a second and
tells you at once if something broke.

## Status

| Stage | Module | State |
|---|---|---|
| Species/sequence table | `src/mura/species_table.py`, `models.py` | working |
| UniProt sequence lookup | `src/mura/uniprot.py` | working — output needs manual checking |
| Google Sheet converter | `src/mura/sheet.py` | working |
| Database | `src/mura/db.py` | working |
| Job generation (AF3 JSON) | `src/mura/jobs.py` | working |
| Job execution on HPC | `src/mura/execute.py` | **not built** — needs your scheduler details |
| Results ingestion | `src/mura/ingest.py` | working |
| Structure webserver | — | out of scope for now |

### What we need from you to go further

Both are marked `TODO(Rick)` in the code:

1. **Your HPC setup** — which scheduler (SLURM, PBS, SGE...), how AF3 is
   installed there, where the weights and sequence databases live, and the GPU
   queue name. Needed for `src/mura/execute.py`.
2. **The flagged isoform labels** — a few rows where the paralog label gives
   two names from different families (`MurA2/MurA`, `MurA1/ MurZ`,
   `MurA2/MurAA`, `MurA1/MurAB`). They're imported with the isoform left as
   `unknown` until you say which family they belong to.

## Where things live

See [docs/layout.md](docs/layout.md) for what each folder and file is for, and
why it's arranged this way. `notes/` is your lab notebook for this project.
