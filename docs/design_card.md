# Design card: supalign (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.833 | 0.833 |
| famsa | 0.154 | 0.167 |
| mafft | 0.500 | 0.583 |
| clustalo | 0.465 | 0.667 |
| kalign | 0.370 | 0.417 |

muscle explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.214.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | Before consistency, guide-tree dissimilarity is one minus the sum of squared sparse combined posterior entries divided by their total mass, clamped to the unit interval, with zero similarity for zero mass. | no family/method fits: pairwise_alignment_score requires the score or expected accuracy of a full pairwise alignment, whereas this statistic averages posterior concentration over all stored entries without selecting a full alignment; alignment_derived_distance requires residue identity in an existing alignment. The posterior_expected_accuracy variant therefore does not repair the method-level mismatch, and unlisted would not be appropriate. |
| assembly_strategy | For large families, greedy facility-location selection on dipeptide cosine scores builds a representative core; each remaining sequence is placed independently against fixed core columns using posterior support from selected nearby hubs, with hub weights adjusted by posterior coverage and unmatched runs combined by insertion-slot padding. | no family/method fits: reference_guided is the closest family, but center_star requires pairwise alignment to one centre sequence and profile_hmm_alignment requires an HMM whose match states define columns; this method instead uses a fixed multi-sequence core alignment and several hubs. It neither recursively aligns cluster members under parent alignments as regressive_alignment requires nor merges independently aligned subsets. Representative and hub selection serve this assembly method, not guide-tree distance estimation. |

Slots in which the mapping found no component: pairwise_distance, iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6, prompt version extraction_v2, 146 anchors checked against the source.
- Mapper: Codex (GPT-6), prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
