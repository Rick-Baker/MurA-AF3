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

### Step 2 — load edits back into the database

`import-sheet` already did this once. Whenever you edit `data/species.csv`
afterwards, load it again:

```bash
uv run mura import-species data/species.csv
```

Rows are matched on `mura_id` and updated, not duplicated, so this is safe to
re-run. If a sequence has a typo or an ID is duplicated, you get one message
listing every problem with its line number, and nothing is imported until it's
fixed.

### Step 3 — write the AF3 input files

```bash
uv run mura make-jobs data/species.csv -o data/jobs
```

This writes one JSON file per species per oligomeric state — monomer, dimer,
trimer and tetramer by default — named like `SAUR_MurA_x4.json`. To test only
monomer and tetramer:

```bash
uv run mura make-jobs data/species.csv -o data/jobs --copies 1 4
```

Each file asks for **three seeds** (`"modelSeeds": [1, 2, 3]`), which gives
3 × 5 = 15 models per prediction. All three seeds go in one file deliberately:
`run_af3.py` searches the MSA once per file and then runs every seed against
it, so three seeds in one file cost one MSA search where three files would cost
three. With `--run_mmseqs` that search is the slow part.

For a small test batch, name the entries you want:

```bash
uv run mura make-jobs data/species.csv --only SAUR_MurA BSUB_MurAA --copies 1 2 4
```

To add more seeds to something already run, point at the old outputs and the
alignments are taken from the `*_data.json` AF3 left there, so no MSA search is
needed (submit these with `--no-mmseqs`):

```bash
uv run mura make-jobs data/species.csv --only SAUR_MurA --seeds 4 5 6 \
    --reuse-msa data/runs/mura_screen/outputs -o data/jobs_moreseeds
```

These files work both ways:

* **alphafoldserver.com** — upload the JSON on the site.
* **Local / HPC AF3** — pass it as `--json_path`.

Keep the `<mura_id>_x<copies>` job names: that's how results get linked back
to the right species automatically.

### Step 4 — run the predictions on Longleaf

```bash
uv run mura submit data/jobs --name mura_screen --dry-run
```

That builds `data/runs/mura_screen/` and writes a Slurm **array** script
modelled on your working submission: `a100-gpu`, `gpu_access`, one GPU, 40 GB,
2 days, `conda activate af3`, then
`/proj/kuhl_lab/alphafold3/run/run_af3.py --input_dir ... --output_dir ...
--run_mmseqs`.

An array is one job with many tasks, so you submit once instead of editing a
script per protein. The inputs are split across tasks, each task getting its
own input and output folder:

```
data/runs/mura_screen/
  submit.sh            # the array script
  manifest.csv         # which prediction ran in which task
  inputs/task-0001/    # the JSONs that task folds
  outputs/task-0001/   # where AF3 writes its results
  logs/                # one Slurm log per task
```

Drop `--dry-run` to submit from Longleaf, or copy the folder there and run
`sbatch submit.sh` yourself. Either way the whole run is one directory you can
move, keep or delete.

Useful options (`uv run mura submit --help` lists them all):

```bash
--per-task 4           # predictions per task; default fits Slurm's 1,001 limit
--max-concurrent 20    # how many tasks run at once (default 20)
--time 12:00:00        # walltime per task
--no-mmseqs            # leave off --run_mmseqs
--mail-user you@unc.edu  # Slurm notifications (off by default)
```

Start with a handful rather than all 1,134: make the jobs for a few species,
submit those, check one output folder, then scale up.

If a task fails, `manifest.csv` says which predictions were in it, so you can
rerun just that one: `sbatch --array=37 submit.sh`.

### Step 5 — read the results back in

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

### Step 6 — look at what you have

```bash
uv run mura report                 # ipTM mean and spread across seeds
uv run mura report seeds           # one row per seed, when a job looks unstable
uv run mura report models          # the top-ranked model of each job
uv run mura report todo            # what hasn't been run yet
uv run mura report --csv > summary.csv
```

The default view is the one to read first. With three seeds per prediction,
`mean_iptm` and `iptm_spread` together tell you whether a borderline score is
real or just one lucky seed: an ipTM of 0.7 that every seed agrees on means
something quite different from 0.7 as the average of 0.5 and 0.9.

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
| Google Sheet converter | `src/mura/sheet.py` | working |
| Database | `src/mura/db.py` | working |
| Job generation (AF3 JSON) | `src/mura/jobs.py` | working |
| Job execution on HPC | `src/mura/execute.py` | working (Slurm array; untested on Longleaf itself) |
| Results ingestion | `src/mura/ingest.py` | working |
| Structure webserver | — | out of scope for now |

### What we need from you to go further

1. **A first real submission on Longleaf.** The array script matches your
   working one, but it has only been checked here, not run on the cluster.
   Submit a small batch and see whether `run_af3.py` is happy being pointed at
   a folder of several JSONs, and whether 2 days is enough walltime for the
   number of predictions per task.
2. **The flagged isoform labels** — a few rows where the paralog label gives
   two names from different families (`MurA2/MurA`, `MurA1/ MurZ`,
   `MurA2/MurAA`, `MurA1/MurAB`). They're imported with the isoform left as
   `unknown` until you say which family they belong to.

## Where things live

See [docs/layout.md](docs/layout.md) for what each folder and file is for, and
why it's arranged this way. `notes/` is your lab notebook for this project.
