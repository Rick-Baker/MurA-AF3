# Filling the 108 missing sequences from UniProt — 2026-12-17

Rick's Overview tab had 486 rows (species × paralog) and **108 with no
sequence and no accession**. All 108 are non-firmicutes, all marked
*Additional candidate*, and the 100 that carry a paralog label say
*Single Copy*. So for this batch the MurA-vs-MurZ call was not the hard part;
the hard parts were organism naming and deciding whether "single copy" holds.

Result: **102 of 108 filled**, 6 with no MurA in UniProt at all.

## How a candidate is chosen

1. Resolve the species name to a UniProt taxid. Exact scientific name first,
   then looser queries, with anything inexact written into the row's notes.
2. Search that taxon for EC 2.5.1.7; if nothing, fall back to the protein name
   and gene `murA`.
3. Keep entries of plausible length (330–600 aa), prefer proteome members,
   de-duplicate by sequence, prefer the strain the table names, then prefer a
   reviewed (Swiss-Prot) entry.
4. Score the chosen hit by global-alignment identity against P84058
   (*S. aureus* MurA1), P65456 (*S. aureus* MurZ) and P0A749 (*E. coli* MurA).

## Things worth knowing

**Gene names cannot call the isoform.** `murZ` is a historical synonym of
*murA* in *E. coli*, *Yersinia*, *Corynebacterium*, *Acinetobacter* and others
— `P0A749` (E. coli MurA) literally has `murZ` as a gene synonym. Most
unreviewed firmicute entries label both paralogs `murA`. Hence the alignment.

**Paralog counting has to be done inside one strain's proteome.** A species
with many sequenced strains returns many distinct sequences that are strain
variants of one gene. Counting across the species made 17 taxa look
multi-copy; counting within the chosen strain's proteome left 5.

**Six taxa have no MurA in UniProt**, and for five of them that looks real
rather than a search failure: their proteomes contain PF00275 (EPSP synthase
family) entries that are all AroA, no MurA. They are *Isosphaera pallida*,
*Rhodopirellula baltica*, *Gemmata obscuriglobus*, *Blastopirellula marina*
(all Planctomycetota) and *Verrucomicrobium spinosum* (Verrucomicrobiota) —
exactly the clades with unusual cell-wall biology, so this may be of interest
in itself. *Spirillum volutans* has UniProt entries but nothing in PF00275.

**Organism renames in the sheet** (all need confirming): Rhodobacter
sphaeroides → *Cereibacter sphaeroides*; Borrelia afzelii → *Borreliella
afzelii*; Bdellovibrio exovorus → *Pseudobdellovibrio exovorus*;
Magnetospirillum magnetotacticum → *Paramagnetospirillum magnetotacticum*;
Spirochaeta thermophila → *Winmispira thermophila*; Planctomyces limnophilus →
*Planctopirus limnophila*; Anabaena sp. PCC 7120 → *Nostoc* sp. PCC 7120.

**Five taxa hold a second MurA-family gene** where the sheet says single copy:
*Kocuria varians* (4 sequences), *Streptomyces griseus*, *Bordetella
bronchiseptica*, *Bordetella parapertussis*, *Nitrospira defluvii*. Worth a
look — a second copy in a non-firmicute is the kind of thing the project is
about.

## How well does the picker agree with Rick?

Checked against 30 randomly chosen rows he had already filled: the exact
sequence he used was among the hits for **27 of 30**. The three misses are
strain-choice differences (UniProt holds the same sequence under several
strains), not wrong proteins. That is the measured agreement, not a guarantee.

## Still to do

- Rick verifies the 102 candidates, starting with the 18 flagged ones.
- The 6 no-hit species need a decision: drop them, or pull a sequence from
  NCBI/IMG instead, where the gene may be annotated when UniProt has nothing.
- The 8 gap rows with a blank paralog label need one.

## One caveat about keying

`fill-sequences` matches candidates to rows by `mura_id`, and those IDs are
generated from the sheet's text. If a species or paralog is renamed upstream
and the table is re-imported, the ID changes and a previously filled row will
look like a new gap. `data/species.csv` is the master copy from here on, so
edit that rather than re-importing the sheet; where a row has a locus tag or
accession, its ID is stable anyway.
