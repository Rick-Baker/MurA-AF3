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

## Sheet import, same day

The "MurA variants" Overview tab was exported as CSV and imported with
`mura import-sheet`. What came in:

* 486 rows, 328 species, no rows rejected.
* 378 rows with sequences; 108 still to be filled in (being looked up from
  UniProt separately).
* Isoform groups as read from the paralog labels: 218 MurA (4 of them marked
  with a `?`), 53 MurZ, 200 single-copy, 15 unknown.
* 719 ipTM values already collected: AF3 server 337, Longleaf 230,
  ColabFold 118, Chai 34.

Ten rows were flagged for checking: four paralog labels that mix the two
families (`MurA2/MurA`, `MurA1/ MurZ`, `MurA2/MurAA`, `MurA1/MurAB`, in
*S. haemolyticus* and the two enterococci), and six rows with no locus tag or
accession, whose generated IDs are therefore numbered by position.

### First thing the collated data shows

Comparing the two AlphaFold 3 runs of the same protein, server versus
Longleaf, over the 89 entries that have both:

* mean absolute difference in dimer ipTM 0.10, in tetramer ipTM 0.07
* but 14 of 89 dimers differ by more than 0.2, and nearly all in the same
  direction: server low, Longleaf high. *Lactococcus lactis* 0.15 vs 0.80,
  *Acinetobacter baumannii* 0.17 vs 0.77, *Klebsiella pneumoniae* 0.17 vs 0.68.

Worth finding out what differs between the two setups before the big run —
MSA depth or database version is the obvious suspect, and if the server's
numbers are the outliers it affects which species currently look like
monomers.

Mean tetramer ipTM by group, server runs only: MurA 0.74 (n=90),
MurZ 0.66 (n=37), single-copy 0.67 (n=36).
