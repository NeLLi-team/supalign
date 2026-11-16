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

Counting the 3 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.286.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | Guide distances are one minus the ratio of squared retained posterior-support mass to retained mass, using the RMS-fused pair matrices before consistency. | No family/method fits: pairwise_alignment_score requires the score or expected accuracy of a full pairwise alignment, but this statistic aggregates retained matrix entries without selecting an alignment; alignment_derived_distance requires aligned-row identity. The other families do not describe this posterior-support statistic. |
| sequence_weighting | For each added sequence, hub contributions receive an additional weight equal to transformed posterior mass divided by the shorter sequence length, multiplying the hub's tree-derived weight. | No family/method fits this additional pair-dependent support weighting: it is neither branch-length sharing or pair weights derived from a tree nor position-based weights from column residue diversity. The underlying tree-derived factor is mapped separately. |
| assembly_strategy | The large-input default branch selects a core by length eligibility and input-order spacing, selects core hubs for each remaining sequence by dipeptide-count cosine similarity, places each sequence independently against fixed core columns, and merges insertion slots by their maximum lengths without aligning the inserted residues to one another. | No family/method fits fixed-backbone placement against several core members: center_star requires one centre sequence or synthesized template, profile_hmm_alignment requires an HMM, and subset_alignment_merge and regressive_alignment require subset or hierarchical cluster alignment absent here. Hub selection changes which support is computed but is not a guide-tree distance method. Insertion-slot assembly determines alignment columns and is not merely output formatting. |

Slots in which the mapping found no component: pairwise_distance, iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6, prompt version extraction_v2, 125 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
