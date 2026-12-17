# data/

Put working data here: your species table, alphafoldserver.com downloads,
local AF3 outputs, and the `mura.db` database.

Everything in this folder is ignored by git (see `.gitignore`) except this
README and the three sequence tables below, because structure files and
databases are large and change often. Back this folder up separately (e.g.
university storage).

Kept in git, because they are small text files that every prediction is keyed
to and worth having a history of:

    species.csv                  # the master table
    species_with_candidates.csv  # the same table with UniProt candidates filled into the gaps
    uniprot_candidates.csv       # the evidence for each candidate (accession, names, taxid, link)

The candidates are **not verified**. Each one is marked
`CANDIDATE - UNVERIFIED` in its notes, with the UniProt accession and link, and
should be checked by hand before the row is moved into `species.csv`.

Suggested layout:

    data/
      species.csv          # the species/sequence table (mura species-template makes a blank one)
      species_with_candidates.csv  # gaps filled from UniProt (mura fill-sequences)
      uniprot_candidates.csv       # evidence for each candidate
      .uniprot-cache/      # cached UniProt responses, so a rerun is quick
      mura.db              # SQLite database (mura init-db creates it)
      jobs/                # AF3 input JSON files (mura make-jobs writes these)
      server_results/      # unzipped alphafoldserver.com downloads, one folder per job
      af3_results/         # local/HPC AF3 output folders, one folder per job
