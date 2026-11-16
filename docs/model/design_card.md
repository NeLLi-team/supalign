# Design card: supalign (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.805 | 0.778 |
| famsa | 0.154 | 0.167 |
| mafft | 0.490 | 0.556 |
| clustalo | 0.465 | 0.667 |
| kalign | 0.359 | 0.389 |

muscle explains the largest share of this tool's components alone (0.778).

## Outside the library

RUS is 0.056: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.048; counting them as unexplained gives 0.262.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.056, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| residue_scoring | `residue_scoring/learned_scores/neural_residue_similarity/unlisted` | published_in_field | vcMSA and ARIES use residue embeddings from a protein language model to decide which residues correspond (McWhite 2023; Hoang 2026), and DLPAlign trains a convolutional and recurrent network and aligns progressively with the posterior probability matrices it calculates (Kuang 2020, abstract). | src/pipeline.rs:194-215; src/embed.rs:144-160; src/encoder.rs:517-524 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | Guide distances are one minus the ratio of the sum of squared stored match posteriors to their total mass, with a zero-mass fallback and clamping, computed before consistency. | No family/method fits literally: pairwise_alignment_score requires the score or expected accuracy of a full pairwise alignment, whereas this statistic aggregates sparsified posterior cells without choosing a full alignment. The nearest variant, posterior_expected_accuracy, would conflate a posterior-moment ratio with an alignment's expected accuracy; alignment_derived_distance also requires an existing multiple alignment. |
| assembly_strategy | Large inputs use a length-eligible farthest-first core selected by normalized embedding summaries, then independently place each remaining sequence against fixed core columns using posterior votes from nearby core members weighted by tree weight and posterior reach; added sequences share insertion slots without aligning their inserted residues to one another. | No family/method fits: the reference is an aligned multi-sequence core supported by several hubs, not one center sequence or a profile HMM. There are no independently aligned subsets to merge and no recursive representative hierarchy as required for regressive_alignment. Core selection and nearest-hub search change the candidate comparisons, so they are methodological parts of this assembly strategy; their embedding dot products do not supply the guide-tree distance matrix or a seed-distance embedding. |

Slots in which the mapping found no component: pairwise_distance, iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6, prompt version extraction_v2, 149 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
