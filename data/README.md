# data/

Put working data here: your species table, alphafoldserver.com downloads,
local AF3 outputs, and the `mura.db` database.

Everything in this folder except this README is ignored by git (see
`.gitignore`), because structure files and databases are large and change
often. Back this folder up separately (e.g. university storage).

Suggested layout:

    data/
      species.csv          # the species/sequence table (mura species-template makes a blank one)
      mura.db              # SQLite database (mura init-db creates it)
      jobs/                # AF3 input JSON files (mura make-jobs writes these)
      server_results/      # unzipped alphafoldserver.com downloads, one folder per job
      af3_results/         # local/HPC AF3 output folders, one folder per job
