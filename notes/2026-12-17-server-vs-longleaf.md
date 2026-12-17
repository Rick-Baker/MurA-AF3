# 2026-12-17 — AF3 server vs Longleaf ipTM: where they disagree

Once both sets of numbers were in one table, they became comparable for the
first time. 89 proteins have been run on both alphafoldserver.com and Longleaf.

## What the numbers show

Taking Longleaf minus server, so a positive number means Longleaf is more
confident:

| | dimer | tetramer |
|---|---|---|
| mean difference | +0.09 | +0.06 |
| median | +0.03 | +0.02 |
| Longleaf higher by >0.05 | 30 of 89 | 25 of 89 |
| server higher by >0.05 | 3 of 89 | 3 of 89 |
| differ by >0.2 | 14 | 10 |

So the two mostly agree, and where they don't, it is nearly always Longleaf
that is higher. It is not random scatter.

## Where the disagreement sits

It is concentrated, and in the worst possible place for the project's claim.

Mean dimer difference by group:

* non-firmicutes **+0.13** (8 of 32 differ by >0.2), firmicutes +0.07 (6 of 57)
* single-copy MurA **+0.14**, MurA +0.06, MurZ +0.06
* by phylum: Pseudomonadota **+0.18** (n=16), Bacillota +0.07 (n=57),
  Actinomycetota +0.01 (n=5)

And it depends on the server's own value: where the server gives below 0.4 the
mean gap is +0.17, where it gives 0.4 or more it is +0.04.

The 14 large dimer disagreements, server then Longleaf:

| | server | Longleaf |
|---|---|---|
| *Acinetobacter baumannii* | 0.17 | 0.77 |
| *Acinetobacter baylyi* | 0.21 | 0.78 |
| *Klebsiella pneumoniae* | 0.17 | 0.68 |
| *Yersinia pseudotuberculosis* | 0.18 | 0.74 |
| *Serratia marcescens* | 0.20 | 0.71 |
| *Vibrio cholerae* | 0.16 | 0.49 |
| *Aliivibrio fischeri* | 0.20 | 0.46 |
| *Caulobacter crescentus* | 0.40 | 0.79 |
| *Lactococcus lactis* MurA | 0.15 | 0.80 |
| *Lactococcus lactis* MurZ | 0.48 | 0.78 |
| *Clostridium acetobutylicum* MurZ | 0.13 | 0.52 |
| *Geobacillus stearothermophilus* MurA | 0.19 | 0.68 |
| *Enterococcus faecalis* (unassigned) | 0.16 | 0.60 |
| *Staphylococcus epidermidis* MurA | 0.47 | 0.70 |

Eleven of the fourteen have a server value between 0.13 and 0.21 — the band
AF3's own documentation calls a failed prediction (below 0.6 suggests failure,
above 0.8 confident) — against Longleaf values of 0.46 to 0.80. It is not a
sequence-length effect: short and long sequences give the same mean gap (+0.11
and +0.08).

## Why this matters

These are mostly the Gram-negative, single-copy MurAs that were expected to be
monomeric. Whether they look like monomers depends on which pipeline produced
the number. The screen cannot mix the two sources and still make that claim.

## The likely cause, and what would settle it

The Longleaf script passes `--run_mmseqs`, so MSAs are built with MMseqs2
against the lab's databases, while alphafoldserver.com uses its own
jackhmmer-based pipeline against Google's. MSA depth and composition drive
interface confidence, and a shallower or differently filtered alignment giving
a collapsed ipTM in the 0.15-0.2 band is exactly the shape seen here.

That is a hypothesis, not a result. The comparison cannot separate the MSA
pipeline from anything else that differs between the two sets of runs — AF3
version, seeds, number of samples, and which of the five models' ipTM was
written into the sheet. The sheet records one number per protein per predictor,
with no seed or sample recorded, so some of the spread could simply be
different samples of the same distribution.

What would settle it, in order of cost:

1. Pick five or six of the big disagreements, e.g. *A. baumannii*,
   *K. pneumoniae*, *L. lactis* MurA, and rerun them on Longleaf **without**
   `--run_mmseqs`. If the ipTM drops towards the server's value, the MSA
   pipeline is the cause.
2. Rerun the same proteins on Longleaf with several seeds, to see how much of
   the gap is just sample-to-sample variation.
3. Keep the MSA depth from each run (number of sequences in the alignment) in
   the database and check whether the gap tracks with it. Not recorded at the
   moment; worth adding to the ingestion if the first test is suggestive.

Whichever way it goes, it is a methods paragraph for the paper rather than a
nuisance: the screen should state which pipeline produced its numbers, and it
should be one pipeline throughout. If it is going to be Longleaf, the ~170
server predictions should be rerun there rather than mixed in.
