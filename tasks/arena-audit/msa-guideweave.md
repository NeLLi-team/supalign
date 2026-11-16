# msa-guideweave (GuideWeave) source audit
Source read: tool/msalign.py (743 lines, the only code file), tool/run.sh, README.md, docs/design_card.md (refinement note). No NOTES.md exists. Refs `N` = msalign.py:N unless a file is named.

## 1. Pair scoring and posterior model
- There is NO posterior model and no HMM. Pairs are scored by a max-sum Gotoh DP (Viterbi) with 3 states M, X, Y: `pair_alignment` (241-331), `pair_score` (152-177, same recursion without traceback). Global, raw BLOSUM62 (18-39), no scale or temperature.
- Gap constants: first gap residue costs 10.4 (`- 10.4` from M or the other gap state, 174-175, 284-285, 296-298), each extension costs 0.4 (174-175, 286, 298); X<->Y direct transitions allowed at open cost (284-285, 296-297).
- Terminal gaps are not free: leading gap = -10.0 once plus -0.4 per residue (158-161, 247-250, 264-267); trailing gap is read from the max of M, X, Y at (n,m) (177, 310-311), so it pays the same open cost.
- Unknown residues are scored as index 0 = Ala (`AA_INDEX.get(ch, 0)`, 165, 173, 259, 270); in `self_score` they count 4 (148).
- Output of a pair alignment is the aligned residue pair list (314-330).

## 2. Ensemble
- Not in the code (one scoring scheme, one alignment per pair).

## 3. Consistency
- No consistency transformation, no intermediate sequences, no rounds. Substitute: a "library" of hard residue links, one entry per aligned residue pair of each pairwise Viterbi alignment, added in both directions (341-343, 359-361, 395-398).
- Use: `consistency_bonus` (486-511) adds to profile-column cell (i,j) the amount 0.8/(sum_w(A)*sum_w(B)) * w_a * w_b for every link between a residue in column i (sequence a of profile A) and a residue in column j (sequence b of profile B); CONSISTENCY_SCALE = 0.8 (51, 500, 509). Added to the match score (559-560). Maximum 0.8 per cell, on a BLOSUM62 scale of -4..11. Direct links only, applied once per profile merge.
- Library coverage (347-400): all pairs if n <= 40 and work <= 80,000,000 cells (350); no library if n <= 40 and 80,000,000 < work <= 200,000,000 (365-372); otherwise only the 3 nearest neighbours per sequence by k-mer distance, sorted by distance, with a total budget of 80,000,000 DP cells, pairs over the remaining budget skipped (378-398). work = sum over pairs len_i*len_j (180-185).

## 4. Guide tree
- Distance, tier 1/2: d = 1 - clamp(pair_score/max(1, min(self_score_i, self_score_j)), 0, 1) (232-233, 357-358, 370-371), self_score = sum BLOSUM62 diagonal.
- Distance, tier 3 (n > 40 or work > 200,000,000): k-mer distance (120-141): sim = weighted mean of shared fraction min-count/min-total for 3-mers (0.50), 4-mers (0.30), 5-mers in a 6-class reduced alphabet (0.20) (125-129; classes 41-48); d = clamp(1 - sim + 0.08*|len_a - len_b|/max(len), 0, 1) (140-141); 1.0 if no k-mers (137-138).
- Linkage: heap-based average linkage, size-weighted update (188-221); node height = d/2 (206).
- Weights (403-420): each leaf sums branch/|child leaves| over the path from the root (409, 414), divided by the mean (417-420), min contribution 1e-6 (409). No other floor.

## 5. Progressive alignment
- Order: recursion over the tree (655-665). Profile-profile global affine DP (514-652): cell score = sum_a freq_A[a]*sum_b freq_B[b]*BLOSUM62[a][b] + bonus (553-560). Column frequencies use weight/total including gap rows and keep only the top 6 residues (437-443), so scores scale with column occupancy.
- Gap costs per column (461-470): rare = max(0.35, min(1.0, nongap)); open = -(8.5*rare + 3.0*nongap); ext = -0.35*rare. Fully occupied column: open -11.5, ext -0.35, first gapped residue 11.85. Column at occupancy 0.35: open -4.025, ext -0.1225. X uses A's column costs (574-576), Y uses B's (586-589). X<->Y at open cost (575, 589). Ends not free (530-534, 549-551, 602-603).

## 6. Refinement
- Only if nseq >= 4 (704). One pass: internal nodes with 1 < size < nseq-1, sorted by |size - nseq/2| (706-710), first 6 if nseq <= 40 else 4 (711-713); then each sequence alone in input order (nseq <= 40) or the 8 highest-weight sequences (715-720).
- Each step splits the alignment into the clade and the rest, drops all-gap columns, re-aligns with the same profile DP and always replaces the alignment (681-699, 714, 720). No score is computed, no acceptance rule, no repeat.

## 7. Large inputs
- Thresholds: n = 40 and work 80,000,000 / 200,000,000 (350, 365, 227 in dead `make_guide`); library budget 80,000,000 (388); refinement 6/4 splits and all/8 sequences (711-719). Pure Python; the thread argument is parsed but unused (724-739).

## 8. Special techniques
- Occupancy-dependent affine gap costs (461-470); occupancy-scaled profile scores (437-443); k-mer fallback guide; link library bonus. No anchors, no profile second pass.

## 9. Build and run
- No build. `bash tool/run.sh in.fasta out.afa threads` (run.sh:4-10) -> `python3 msalign.py in out threads` (msalign.py:724-726). Python standard library only (2-7).
- FASTA reading: ID = first token of header with commas replaced by spaces (76-79); only '-' is stripped, '.' is kept as a residue (84); duplicate IDs or empty sequences abort (89-95). Output headers are IDs only (739). Output uses input order (733-735), width 80 (107).

## 10. README vs code
- README bullets match: tree from pair scores or k-mer distances by sequence count and work, BLOSUM62 profiles with position-dependent gaps and a residue-match library "when available", refinement of selected splits and sequences.
- README does not say: refinement has no objective or acceptance test (681-699; stated in docs/design_card.md), the library only holds hard Viterbi links with bonus <= 0.8, large inputs get at most 3 neighbours per sequence, unknown residues are scored as Ala, '.' is not stripped, threads are ignored.
- Dead code: `make_guide` (224-238) and `build_pair_library` (334-344) are never called (main uses `make_guide_and_library`, 728).
