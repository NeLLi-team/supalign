# How supalign works

supalign aligns protein sequences in five stages. The first stage is what
sets it apart: residue-pair scores come from a learned encoder that was
trained for structural alignment, and these scores feed a posterior-consistency
pipeline instead of a single template alignment.

## 1. Residue scores

Each residue is mapped to a unit vector of 128 values. The score of aligning
residue `i` of one sequence with residue `j` of another is

    logit(i, j) = gain * (scale * dot(v_i, v_j) - null) + shift
                  + sub_mix * BLOSUM62(a_i, a_j) * ln(2) / 2

and the emission odds of the pair model are `exp(logit)`.

Without a model, the odds come from substitution matrices. Every pair of a
core alignment is scored by two pair models that differ only in their odds:
BLOSUM62 (`2^(score / (2 * temp))`) and Gonnet PAM 250
(`10^(score / (10 * gonnet_temp))`, with `gonnet_temp` 0.8). The two posterior
matrices are combined entry by entry as their root mean square,
`sqrt((P1^2 + P2^2) / 2)`, the rule that MSAProbs uses for its two models.
Pairs of an added sequence (section 5) and the `--fast` preset use the
BLOSUM62 model alone. The combined matrix is not a probability distribution:
where the two models disagree, a row can sum to more than one (at most the
square root of two). The consistency step clips coverage and combined values
at one. Residues outside the 20 amino acids have odds `2^(-1/2)` in the
BLOSUM62 model and one in the Gonnet model, as in the two published tables.

Two encoders produce the vectors:

- **Teacher**: the frozen ESM-2 650M language model, a learned mix of its 34
  hidden layers, and a two-layer head. The head was trained on 15,162 pairs of
  CATH domains that TM-align superposes (positives: residue pairs within 5 A).
  The loss is a cross-entropy over the partner residues plus a "no partner"
  class, in both directions.
- **Student**: ESM-2 35M, fine-tuned to reproduce the teacher. Its loss has
  three parts: the cosine distance to the teacher vector of each residue
  (104,642 Swiss-Prot sequences), the teacher's soft alignment of homologous
  sequence pairs (Kullback-Leibler divergence, 677,680 pairs), and the
  structural alignment loss of the teacher.

Both run inside the binary on CPU (`src/encoder.rs`). The teacher can also run
on a GPU: `ml/embed_server.py` keeps it loaded, and the binary sends it one
request per input (`--embed-server`).

Training data exclude detectable homologs of the benchmark proteins: every CATH superfamily
with an MMseqs2 hit (E-value at most 0.01) to any benchmark sequence was
removed, as was every Swiss-Prot cluster with such a hit. The gain, shift, gap
and mixing settings were fitted on CATH superfamilies held out from head
training (`bench/calibrate.py`), not on the benchmarks.

## 2. Pair posteriors

For each sequence pair, the forward-backward algorithm gives the posterior
probability that two residues are aligned (`src/pairhmm.rs`). The model has a
match state and two pairs of gap states (short and long gaps). An alignment is
a core that starts and ends with a match; residues outside the core are
unaligned flanks, with a weight per flank that mixes a short, costly kind and
a long, cheap kind. Terminal extensions and missing domains therefore cost
little, while short overhangs are pulled into the alignment. Without a model,
inputs aligned as a whole use costly short flanks (0.9 per residue) and rare
long ones (1%), which raised the dev scores of distantly related and trimmed
sequences; large inputs and the model modes use cheap flanks (0.995 per
residue).

The recursion runs in probability space, in single precision, with one scale
factor per row. The horizontal gap recurrence, which is serial, is unrolled
eight steps into a short filter, so every inner loop is a vector loop
(`src/kernels.rs`).

One scale per row keeps about 38 orders of magnitude inside a row. That is
not enough when a pair has two strong alignments that cannot lie on one path,
such as swapped domains or some repeat arrangements: the alignment that
starts later is lost. Two identities detect this: the partition function from
the forward pass equals the one from the backward pass, and the
posterior probabilities of the places a residue can be in (matched, in a gap,
before the aligned core, after it) sum to one in every row. Each of these is
a product of a forward and a backward value, so a row in which the two passes
kept different alignments sums to less. When a test fails by more than 2%,
the pair is recomputed in double precision, and if that fails too, in log
space. On BAliBASE about 1.2% of the pairs take the double-precision path
and 0.01% the log-space path.

The first row of the forward pass is not scaled yet, so the settings are
limited to a range in which a flank weight times an emission cannot
underflow there (`pairhmm::EMISSION_RANGE`).

## 3. Consistency

Each pair matrix is replaced by a weighted mean of itself and of the products
through third sequences (`src/consistency.rs`). Two details differ from
ProbCons:

- **Coverage weighting.** A third sequence votes with the weight
  `absent_vote + (1 - absent_vote) * max(a_x, a_y)`, where `a_x` and `a_y`
  are the probabilities that the two residues have any partner in it.
  With `absent_vote = 1` this is the plain transformation: a sequence that
  lacks the region votes zero, which favours regions that all sequences
  share over a domain that only two of them share. That is the setting for
  inputs aligned as a whole. With `absent_vote = 0` a sequence that lacks
  the region does not vote. That is the setting for the core of a large
  family: its sequences are chosen to cover the family, many lack regions,
  and with full votes the posteriors shrink until the alignment falls apart.
- **Bounded cost.** At most 64 third sequences are used per pair (those with
  the largest weight times similarity to both), and factors below 0.03 are
  skipped.

## 4. Guide tree and progressive alignment

A UPGMA tree is built from `1 - sum(P^2) / sum(P)` of each pair matrix, with
ClustalW-style sequence weights. Groups are merged along the tree by a dynamic
programme over their columns that maximises the weighted sum of posteriors of
the residue pairs it brings together (`src/progressive.rs`). Columns without
support in the other group stay out of the programme and are placed between
its columns afterwards.

## 5. Large families

Large inputs are aligned as a core plus added sequences
(`src/pipeline.rs`). With a model this starts above 64 sequences, with a core
of 64 and 24 core sequences per added sequence. Without a model it starts
above 150 sequences, with a core of 24 and 14 core sequences per added
sequence. `--fast` starts above 24 sequences, with a core of 24 and 8 core
sequences per added sequence. If `whole_max` is set below `core_max`, an
input between the two becomes a core without added sequences.

The core is chosen among sequences at least three quarters as long as the
median (among all sequences when fewer than the core size are that long).
The choice never uses the position of a sequence in the input; ties and the
order of floating-point sums can still change a pick. With a
model it is a farthest-first traversal on the mean residue vector of each
sequence, which spreads the core over the family. Without a model the
summary of a sequence is its dipeptide composition, where the most distant
sequences are often unrelated; the core is then a set of representatives,
found by greedy facility location: each step adds the sequence that raises
the summed similarity of all candidates to their nearest core sequence most.

An added sequence is compared with its nearest core sequences. Every entry
of these posterior matrices votes for the core column of its core residue,
with the weight of the core sequence times the share of the added sequence
that this core sequence aligns. A dynamic programme over the columns that
received votes then places the residues. Residues without a column go to
insert columns.

Version 0.1.0 chose the core without a model as evenly spaced sequences in
input order. In QuanTest2 the three reference sequences come first, so the
first reference sequence was always in the core, and the scores of the two
no-model modes on QuanTest2 were too high: by 0.016 SP and 0.018 TC for the
default and by 0.005 SP and 0.004 TC for `--fast` on all 151 families, and
by 0.041 SP for the default on the dev split, on which the choice had been
selected (`tasks/METHODS.md`, "Input-order artifact"). Version 0.1.1 removed
this choice.

## What was tried and dropped

Evidence for each item is on the dev split, in `work/runs/` (see
`tasks/METHODS.md`).

| Idea | Result |
| --- | --- |
| Three consistency rounds, plain normalisation | BAliBASE SP 0.799 against 0.858 |
| Coverage weighting for inputs aligned as a whole | BAliBASE SP 0.905, TC 0.656 against 0.916, 0.674 with full votes |
| Full votes in the core of large families | QuanTest2 SP 0.818 against 0.874 |
| Repeat the direct estimate when a third sequence lacks the region | BAliBASE TC 0.554 against 0.597 |
| Tree-edge refinement after the progressive stage | No gain overall; RV20 TC 0.586 against 0.625 |
| Fit pair settings by log loss or Brier score | Softer posteriors, lower alignment accuracy |
| Low-rank fine-tuning of ESM-2 650M for the teacher | No gain over the frozen model |
| A 2.4M-parameter convolutional student | Pair F1 0.52, the level of BLOSUM62 (0.51) |
| ESM-2 8M as the student | Validation top-1 0.49 against 0.59 for ESM-2 35M |
| Even spacing of core sequences, with embeddings | QuanTest2 SP 0.854 against 0.880 for farthest-first |
| Core without a model: evenly spaced in input order | Depends on the input order and profits from reference sequences that come first (QuanTest2 dev SP 0.804, but 0.763 with shuffled input); removed |
| Core without a model: farthest-first, most central, or spread by centrality | QuanTest2 dev SP 0.775, 0.761 and 0.804 against 0.805 for representatives (all with direct votes and 24 core sequences per added sequence) |
| Representatives as the core with embeddings | QuanTest2 dev SP 0.876 against 0.886 for farthest-first |
| A consistency step through the core's pair matrices before an added sequence votes for columns | Slower and less accurate than direct votes: QuanTest2 dev SP 0.794 against 0.802 without a model (64 s against 39 s), 0.877 against 0.886 with teacher embeddings |
| A second placement pass in which every added sequence votes through its nearest sequences of the whole input and their columns | No gain: QuanTest2 dev SP 0.800 against 0.802 with 8, 14 or 24 neighbours, for 1.2 to 2.9 times the time |
| More core sequences per added sequence, or a larger core, without a model | Flat: QuanTest2 dev SP 0.797 to 0.805 for cores of 16 to 48 and 14 to 48 core sequences per added sequence |
| A second BLOSUM62 pair model at another temperature (0.6 to 1.3), no model | No consistent gain: BAliBASE SP 0.884 to 0.887 against 0.886, HOMSTRAD SP 0.836 to 0.851 against 0.848 |
| Pair posteriors raised to the power 0.8 before consistency, no model | A small gain alone (BAliBASE TC 0.637 against 0.632) and none with the Gonnet second model (TC 0.643 against 0.645) |
| The Gonnet second model also for added sequences of large families | QuanTest2 SP 0.807 against 0.804 with the second model in the core only, for 58% more time |
| The Gonnet second model in `--fast` | BAliBASE SP 0.877 against 0.872 but TC 0.575 against 0.579, for 41% more time |
