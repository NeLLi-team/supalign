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

## Coverage of the biocode-arena organization

The organization held 144 repositories on 2026-11-15 (`gh api
orgs/biocode-arena/repos`): 16 assembly, 18 binning, 19 clustering, 12 gene
calling, 18 homology search, 20 MSA, 18 phylogeny, 11 read mapping and 12
variant calling tools. All 20 MSA repositories were cloned, and every source
file under their `tool/` directories was read on 2026-11-16 (four reader
agents, five repositories each; source sizes 219 to 2,701 lines). The design
lines below state what the code does by default. The notes of the audit, with
a file and line for each statement, are in `tasks/arena-audit/<repository>.md`.
Six statements were checked again by hand against the cited lines
(`tasks/METHODS.md`, "Source audit of the arena aligners"); all six held.
"TC" is the mean arena total-column score in the results feed of
nelli-bio-bench, where the survey recorded it.

| Repository | Default design in the code | Evidence | TC |
| --- | --- | --- | --- |
| `msa-posteriorweavegpu` | Two global pair models, a five-state BLOSUM62 pair HMM and a three-state Gonnet 250 partition function, combined half and half by root mean square; two weighted consistency rounds, a profile re-scoring pass, two more rounds; UPGMA on `1 - MEA / min(length)`; progressive stage without gap costs; refinement off | `main.cpp:243-247`, `307-311` | 0.635 |
| `msa-posteriorweave` | Three models combined by weighted root mean square: Gonnet 250 global partition function (0.40), five-state BLOSUM62 pair HMM (0.40), local partition function (0.20); two consistency rounds weighted by expected accuracy; progressive stage without gap costs; refinement that accepts only improvements | `msa.cpp:242-244`, `623` | top ten |
| `msa-plaitmsa` | One five-state BLOSUM62 pair HMM; posteriors raised to a power between 0.6 and 1 for small divergent families; two consistency rounds; profile alignment with an open-only gap cost and free end gaps; refinement off | `main.cpp:1363-1373` | top ten |
| `msa-column-accord` | Three pair HMMs (BLOSUM62, BLOSUM45, Gonnet) averaged with equal weight; two consistency rounds over up to 32 third sequences, then posteriors raised to the power 0.75; 60 split refinements, each accepted without a test | `align.cpp:69`, `562`, `876` | top ten |
| `msa-pmsa` | Five-state pair HMM with BLOSUM62 odds at temperature 0.85; two consistency rounds; progressive stage without gap costs; 100 random split refinements, each accepted without a test | `msa.cpp:123`, `626`, `640` | top ten |
| `msa-fable` | One five-state pair HMM (the partition-function model in the code is off); two consistency rounds with direct weight 4 and at most 40 third sequences; merge score weighted by similarity cubed; refinement accepted without a test | `msa.cpp:75`, `414`, `948` | top ten |
| `msa-triocons` | Two averaged pair models (BLOSUM45, BLOSUM50) with two gap components; two plus one consistency rounds; posteriors rescaled for the assembly only; each sequence realigned to the profile of the others; wall-clock cut-offs at 450 s and 2,400 s | `aligner.cpp:396-419`, `452`, `472` | top ten |
| `msa-palisade` | One pair HMM; consistency with ClustalW-style tree weights; profile alignment with a linear gap cost that also charges end gaps; refinement accepted without a test | `:61-62`, `484-486`, `588` | top ten |
| `msa-chorusmsa` | Five-state pair HMM at three divergence settings, fused with a partition function; pairs below similarity 0.62 are scored again against profiles; two sparse consistency rounds (one above 65 sequences); refinement that accepts only improvements | `posterior.hpp:556-613`, `consistency.hpp:249-285` | 0.603 |
| `msa-latticealign` | One three-state pair HMM; a second model only when lengths differ by more than 150; two consistency rounds with direct weight 2 and the 12 best third sequences above 24 sequences; two refinement passes accepted without a test | note | 0.598 |
| `msa-resichord` | Five-state pair HMM in log space. The ProtT5 mode needs `models/weights.f16`, which the repository lacks, so this source runs its BLOSUM62 fallback | `pipeline.sh:9` | 0.342 |
| `msa-guideweave` | Python; no posteriors: pairwise Viterbi alignments give a bonus of at most 0.8 to linked residues in a profile alignment; one refinement pass; the thread argument is ignored | `msalign.py:51`, `500`, `509` | 0.489 |
| `msa-posteriorloom` | Three-state pair HMM with fixed transitions; Smith-Waterman pairs get a posterior of at least 0.55; one consistency round with direct weight 3; refinement gated by the objective | note | 0.483 |
| `msa-helixweave` | Viterbi alignment plus a three-state posterior over the overlap, combined by votes into a library (up to 46 sequences); above 42 sequences, sequences are added one by one | note | 0.475 |
| `msa-profile-stitch` | No probabilistic model: integer profile alignment on a k-mer and Smith-Waterman tree; the consistency code is never switched on | `main.cpp:68`, `72-92` | 0.425 |
| `msa-sparkalign` | C; no posteriors: a library of hard global and local alignments up to 32 sequences, Henikoff weights, position-specific gap opening, refinement that accepts only improvements | `engine.c:38-58` | 0.400 |
| `msa-threadalign` | Profile alignment; its "consistency" counts how often two residues share a column of earlier alignments; three rebuild rounds and three refinement rounds accepted without a test | `msa.cpp:621-629` | 0.373 |
| `msa-cborg-ultra-high-gpu-20261114-v1` | No pair HMM by default: three Viterbi gap settings summed into a transitive library; guide-tree distances from full dynamic programming on the GPU | `main.cpp:132`, `210-212` | 0.363 |
| `msa-petalalign` | No posteriors: hard pairwise alignments give bonuses, with a bonus for triangles; 3-mer UPGMA tree; three refinement rounds that accept only improvements | note | not recorded |
| `msa-profalign` | BLOSUM62 profile alignment on a k-mer UPGMA tree; sum-of-pairs refinement; consistency off by default | note | not recorded |

"note" in the evidence column means that the lines are listed in the audit
note of that repository.

What the source shows beyond the READMEs:

- **Posterior ensembles are the mark of the strongest tools.** Five tools
  combine two or more pair models by default (PosteriorWeaveGPU,
  PosteriorWeave, Column Accord, ChorusMSA, TrioCons), and four of them use a
  second substitution matrix (Gonnet 250, BLOSUM45 or BLOSUM50). LatticeAlign
  adds a second model only when the two lengths differ by more than 150.
  Seven more run one posterior model. Seven have no posterior model; the five
  of them with a recorded TC score 0.363 to 0.489.
- **Refinement is rarely tested.** Eight tools replace the alignment after
  each refinement step without comparing scores (Fable, Palisade, Column
  Accord, pmsa, LatticeAlign, ThreadAlign, GuideWeave, ResiChord).
- **Three substitution tables are wrong.** SparkAlign's BLOSUM62 differs from
  the standard matrix in 5 cells (for example Y-Y is -1 and Y-W is 7),
  ThreadAlign's in 13 residue pairs and Profile-Stitch's in 71 of 400 cells.
- **Three READMEs say that the source was not retained**, but the source is
  in the repository (Palisade, HelixWeave, ThreadAlign). PlaitMSA's header
  comments describe several models and a refinement that are off.
- **No repository holds an ablation in code.** The effect sizes quoted for a
  second model, for flattening and for end-gap states come from the authors'
  notes, measured on a few families.

supalign tested three of these techniques on its dev split (`doc/design.md`,
"What was tried and dropped"). A second pair model on the Gonnet 250 matrix raised the
accuracy without a language model and is now the default. A second BLOSUM62
model at another temperature and posteriors raised to a power gave no gain.
Not tested here: a partition-function model, a local-alignment model, profile
re-estimation of divergent pairs, and realigning each sequence to the profile
of the others.

nelli-bio-bench holds 25 MSA submissions (`submissions/msa/`); these are the
25 AI-written aligners of this survey. The 20 repositories publish 20 of
them. The others were read as submissions, among them SpiralAlign and Tessera
(both among the ten strongest), a second tool named PrismAlignGPU and a
ProbCons-style tool by Grok that is not in the results feed.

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
