# msa-helixweave source audit (C++17/OpenMP, tool/proalign.cpp 709 lines; read fully; no NOTES.md in repo)
Paths relative to tool/. README says only "Method unknown / Source code not retained" (README bullets), so all facts below come from code.

## 1. Pair scoring and posterior model(s)
- Two pair models, both BLOSUM62 only (B62 table 53-74; unknown residue: 2 if identical and not X, else -1: 82-87):
  (a) integer affine overlap alignment (Viterbi): score = 10*BLOSUM62, GO=-85, GE=-9 (-2 if g_long_gaps); first gap residue costs GO, further ones GE (align_pair 97-145, constants line 99, emission 113). Overlap mode: free leading gaps (py[j]=0, cx[0]=0: 104,107) and free trailing (best over last row or last column: 122-125). Gives identity, positive, coverage (140-143).
  (b) 3-state (M,X,Y) pair-HMM/CRF forward-backward, global within a window = Viterbi overlap +/-6 residues (compute_posterior 175-238; window 176-185). Emission = 0.56*BLOSUM62 (194,208); GO=3.7, GE=0.47 (0.08 if long gaps) in nats (186) i.e. open 6.6, ext 0.84 BLOSUM units; no X<->Y transitions; flush start gap costs -GO-(k-1)*GE (190-191). Posterior kept if p>=0.008 and lp>-20 (218-219); top 8 per row (230-234).
- Terminal handling in (b): global inside the window, so unaligned ends outside the window are free by construction.

## 2. Ensemble
- Not in the code: one posterior model only. Viterbi map and posterior are combined as votes in the library (see 3).

## 3. Consistency transformation (ConsistencyLibrary 264-340)
- Enabled only if n<=46, total residue-product cells <=6.5e8, max pair cells <=5e6, and no internal inserts (278).
- Per ordered pair (s,t), residue i: votes accumulate: direct Viterbi partner +0.5 (317); each posterior partner +2.0*p (318-319); for every other sequence k: Viterbi s->k->t +0.25 (320-323); and posterior composition using top-4 x top-4 partners: +p_sk*p_kt (324-331). No normalisation, no iteration (single round); all k used, no intermediate selection.
- Keep top 5 votes with vote >= 0.08*n; stored weight = vote/n (333-335). Self maps weight 1 (293-300).
- Profile DP adds 7.0*w_a*w_b*weight to the cell score (439, 446). Objective for refinement adds 7.0*weight for matching library entries (617).
- Consensus step: library weight += 0.70 (cap 1.7, new entries 0.70) for residue pairs aligned identically in both the UPGMA result and the NJ result (augment_consensus 361-373).

## 4. Guide tree
- Distance: k-mer vector, 3-mers in 8-class reduced alphabet (AG|ST|DE|NQ|KR|ILMV|FWY|other, 240-251), sqrt counts, cosine distance dk=1-cos (252-260, 683).
- If library enabled: sim = sqrt(min(1,coverage))*(0.72*ai+0.28*ap), ai=max(0,(identity-0.045)/0.955), ap=max(0,(positive-0.20)/0.80); d = 0.64*(1-sim)+0.36*dk (685-686).
- Trees: UPGMA (true unweighted-leaf average, 526-545) and neighbour joining (546-566); both built on the same d.
- Sequence weights inside profiles: position-based Henikoff, w += 1/(kinds*count), normalised to sum 1 (profile_weights 375-388); no global tree weights.

## 5. Progressive alignment (align_profiles 413-523)
- Cell score = sum_{x,y} f_x f_y * B62(x,y) with negative scores scaled by (0.55+0.45*close), close = clamp((0.60 - mean cross-distance)/0.22,0,1) (419-432), minus 0.55*(occ_A*(1-occ_B)+occ_B*(1-occ_A)) (433), plus 7.0*w*w*library weight (439,446).
- Gaps (per column occupancy occ): open = -(5.7+2.3*close)*occ - (0.15+1.85*close); ext = -(0.48+0.12*close)*occ - (0.03+0.07*close) (425-426, 461-462, 478-479). Long-gap states (only if g_long_gaps): open -15*occ-3.0, ext -0.035*occ-0.005 (463-464, 480-481). 5 DP states (M,X,Y,LX,LY).
- Terminal gaps free (py[j]=0 start; best end over last row/column; 456-460, 490-493).
- Order: if n>42 or no library: NO tree-guided merge; progressive_ordered adds sequences one at a time to a growing profile, starting from the most central (mean dist + 0.35*|ln(len/median)|), then the unused sequence with minimum nearest-chosen distance + 0.30*|ln(len/median)| (572-593, 691-695). Else UPGMA tree progressive, then NJ tree progressive (696-699).

## 6. Refinement (refine 628-652; objective 605-627)
- Kind: bipartition realignment, single pass over a short list: internal tree nodes (excl. root) with balance min(k,n-k), plus the most isolated sequences (4, or 14 if n>42) ranked first (632-638).
- Number of tried cuts: limit = 0 if n>80; 10 if n<=16; 7 if n<=42; else 3; capped at 2 if no library and long gaps (639-641).
- Acceptance: new objective >= old - 1e-5 (`now+1e-5>=old`) and width <= old width + max(8, width/10) (649). Objective = mean over pairs of BLOSUM62 on aligned pairs + 7.0*library weights - 5.85 gap open - 0.48 gap extension for internal gaps (620-621).
- Refine is applied to each tree result (697, 699, 704) and the final output is the library-consensus pass only; UPGMA and first NJ results are discarded without comparison (700-706).

## 7. Large inputs
- g_long_gaps = maxLen > median+150 and maxLen*10 > median*17 (675); g_internal_inserts = g_long_gaps && n>4, else detect_internal_inserts (676, 147-163).
- Library off for n>46 or heavy/long inputs (278). Ordered insertion path for n>42 or library off (691). No refinement for n>80 (639). No other length cap (full (na+1)(nb+1) DP and trace matrices per merge).

## 8. Special techniques
- Consensus/"reinforce" second progressive pass with library weights boosted where UPGMA and NJ alignments agree (361-373, 701-705).
- Distance-dependent scoring: negative-score scaling and gap penalties vary with the profile-pair divergence "close" (419-426).
- Orphan-first refinement ordering (636-638). Long-gap states (463-464).

## 9. Build / run
- bash tool/build.sh : g++ -O3 -DNDEBUG -std=c++17 -fopenmp -march=native proalign.cpp -o proalign
- bash tool/run.sh in.fasta out.afa 8 -> proalign in out threads (run.sh; main 667 needs exactly 4 argv). Output unwrapped (one line per row, 661).

## 10. README vs code
- README gives no method ("Method unknown", "Source code not retained") although 709 lines of source are present; README provenance says tree hash differs from the benchmarked artifact (byte identity unverified).
- Code behaviour not in the README: everything above (no description exists).
- Final output is the consensus re-run only, not the best of the three candidates (700-707).
