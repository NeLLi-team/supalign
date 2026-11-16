# What works in protein multiple sequence alignment (survey, 2026-11-15)

This page records what the survey found before supalign was designed: the
state of the biocode-arena MSA leaderboard, the algorithms of the 25
AI-written aligners, ARIES, and the recent literature. Numbers come from the
nelli-bio-bench repository (read-only) unless a paper is named.

## The benchmark

- Arena core: BAliBASE 3, RV11-RV12 (82 families) and RV20-RV50 (136 families).
  The primary metric is the total-column score (TC) on core columns; Quality is
  100 x mean TC over the two sets.
- ARIES comparison cohort (ongoing on 2026-11-15): BAliBASE (218 families),
  HOMSTRAD (571, median 2 sequences) and QuanTest2 (151 families of 1000
  sequences, 3 scored). Metrics: sum-of-pairs (SP) and strict TC, at 8 threads
  and 64 GiB per family.

| Tool | BAliBASE SP / TC | HOMSTRAD SP / TC | QuanTest2 SP / TC |
| --- | --- | --- | --- |
| ARIES | 0.874 / 0.590 | 0.901 / 0.839 | 0.811 / 0.714 |
| PlaitMSA | 0.876 / 0.601 | 0.849 / 0.785 | 0.785 / 0.695 |
| Column Accord | 0.878 / 0.598 | 0.859 / 0.797 | 0.723 / 0.620 |
| PosteriorWeaveGPU | 0.881 / 0.625 | 0.848 / 0.781 | 0.693 / 0.593 (9 failures) |
| MAFFT 7.526 `--auto` | 0.867 / 0.588 | 0.830 / 0.766 | 0.757 / 0.662 |

Source: `work/aries-benchmark-20261114/provenance/paper-progress-20261115T1954Z.json`
in nelli-bio-bench. Failures count as zero.

## One recipe behind every strong AI-written tool

All ten strongest arena tools (PosteriorWeaveGPU, PlaitMSA, Column Accord,
pmsa, Fable 5.1 alignment, TrioCons, PosteriorWeave, Palisade, Tessera,
SpiralAlign) implement the ProbCons and MSAProbs design:

1. Posterior match probabilities of all sequence pairs from a pair hidden
   Markov model or a partition function over BLOSUM or Gonnet scores, kept
   sparse (cutoff 0.005 to 0.01).
2. Two rounds of the consistency transformation.
3. A UPGMA guide tree on 1 - expected accuracy / shorter length, usually with
   ClustalW-style sequence weights.
4. Progressive alignment that maximises the summed posteriors, with almost no
   gap penalty.
5. Optional refinement by realigning tree bipartitions.

What separated the top three:

- PosteriorWeaveGPU: an ensemble of a pair HMM and a partition function, a
  second pass with profile emissions, a consistency cutoff that scales with
  the lost probability mass, cheap terminal gaps, and a GPU kernel.
- Column Accord: three substitution matrices at different divergence, a
  flattening exponent (P^0.75), 32 weighted intermediates per pair.
- PlaitMSA: symmetric termination, a guide distance of 1 - sum(P^2) / sum(P),
  and posterior flattening for small divergent families.

Reported failures (from the tools' own notes): refinement was neutral or
harmful in three tools; three or more consistency rounds lost accuracy; weighting
intermediates by reliability lost accuracy; a third or fourth scoring model
added nothing. All tools tuned on eight development families, where one family
moves the mean TC by 0.044.

Cost: O(N^2 L^2) for pairs and O(N^3 L) for consistency, with no banding.
PosteriorWeaveGPU ran out of memory on nine 1000-sequence families.

## ARIES

ARIES (Hoang, Armour-Garb and Singh, bioRxiv 2026, doi:10.64898/2026.01.02.697423)
embeds residues with ESM-2 650M (last nine layers concatenated), scores residue
pairs by a windowed, reciprocal-weighted embedding similarity, builds a template
from a few medoid sequences, and aligns every sequence to the template by
gap-free dynamic time warping. It has no consistency step and no refinement;
the authors list both as future work. It leads on HOMSTRAD and QuanTest2 and
is behind the consistency tools on BAliBASE. In the comparison it needed 2359 s,
3280 s and 8840 s for the three datasets on an RTX A6000, largely Python
start-up and per-anti-diagonal GPU calls.

ResiChord, an arena tool that fed ProtT5 cosine similarity into a pair HMM
with consistency, reached the highest BAliBASE TC of any tool in its working
runs (0.748 on RV11-12, 0.619 on RV20-50) but was 3 to 13 times slower than
PosteriorWeaveGPU, and its weights are not in its repository.

## Literature, 2021 onward

Searches: `tasks/polars-dovmed-runs/20261115-msa-plm/` (PMC and bioRxiv).

- Language-model residue similarity improves pairwise alignment of remote
  homologs: embedding-based alignment (EBA, Bioinformatics 2024,
  doi:10.1093/bioinformatics/btad786), the E-score work with Ankh embeddings
  (Proteins 2026, doi:10.1002/prot.70143), and OTalign, which treats alignment
  as optimal transport and fine-tunes the language model for alignment
  (Bioinformatics 2026, doi:10.1093/bioinformatics/btag476).
- Language models inside MSA tools: vcMSA (bioRxiv 2022,
  doi:10.1101/2022.10.21.513099), learnMSA2 (Bioinformatics 2024,
  doi:10.1093/bioinformatics/btae381) and ARIES.
- Speed and scale without learned scores: FAMSA2 (bioRxiv 2025,
  doi:10.1101/2025.07.15.664876) and TWILIGHT (Bioinformatics 2025,
  doi:10.1093/bioinformatics/btaf212).

## The gap that supalign fills

No tool combined these four things:

1. Learned residue scores trained for alignment on structural alignments,
   instead of raw language-model similarity.
2. The posterior-consistency pipeline that wins on BAliBASE.
3. A mode for large families that keeps consistency-level accuracy.
4. A compiled implementation without per-family Python start-up, and a
   distilled encoder that runs on CPU.
