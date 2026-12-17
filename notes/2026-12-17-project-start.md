# 2026-12-17 — project start

## The finding this project is built around

* *S. aureus* MurA: predicted as a dimer by an AlphaFold screen, and shown
  in vitro (gel filtration, mass photometry) to be a high-MW oligomer,
  ~300 kDa and above.
* *S. aureus* MurZ (the paralog): monomer, both predicted and in vitro.
* AF3 higher-order predictions: tetramers give the best ipTM.

Firmicutes generally carry two isoforms: MurA/MurA1/MurAA (related to
non-firmicute MurA, e.g. *E. coli*) and MurZ/MurA2/MurA3 (firmicute-specific,
expressed under cell-wall stress).

Non-firmicute MurAs were expected to be monomers, but AF3 dimer and tetramer
predictions for many bacterial MurAs come out with high ipTM, with a few
exceptions. That is the question the species-wide screen is meant to settle.

## Where the data stands

* ~300 bacterial species identified across the clades.
* Some AF3 runs done by hand on alphafoldserver.com; more than half still to run.
* Plan: move the bulk of the runs onto the university HPC.

## What was built today

The repository foundation only — no AF3 runs. Species/sequence table with
validation, SQLite schema for predictions and confidence metrics, AF3 input
JSON generation, result parsing for both alphafoldserver.com downloads and
local AF3 output, and tests. See README.md.

## Open questions

1. HPC scheduler and AF3 installation details (needed for `mura submit`).
2. Format of the existing ~300-species list, so it can be converted rather
   than retyped.
3. Which oligomeric states to run for the whole set — 1/2/3/4 is the current
   default. Trimers may be worth dropping to save GPU time if they are never
   informative.
4. Seeds per job: the server's default is one seed, five models. For the
   HPC runs, more seeds per species would make the ipTM comparison more
   solid, at proportional cost.
