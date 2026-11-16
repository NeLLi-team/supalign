# msa-profile-stitch: source audit (all of tool/main.cpp (485 lines), run.sh, build.sh read; there is no NOTES.md)
Paths relative to tool/. Line numbers = main.cpp. Single-threaded, integer-score profile aligner. No probabilistic model.

## 1. Pair scoring / posterior model
- No pair HMM, no posteriors, no forward/backward, not in the code. Scoring is integer BLOSUM62-like column-column scores (sec 5) and a Smith-Waterman score for the guide tree (sec 4).
- Substitution table `sub[26][26]` default -2 for letters outside the 20 (B,Z,J,O,U...), X(index 23) vs anything -1, X/X +1 (:63,69-96). Unknown non-letter chars map to 23 (:30-34).
- THE TABLE IS NOT BLOSUM62: the 20x20 literal (:72-92) differs from standard BLOSUM62 in 71 of 400 cells (checked by text comparison against the table in msa-plaitmsa main.cpp:65-86, identical to msa-latticealign aligner.cpp:18-38). It stays symmetric. Examples: R-L=+2 (std -2, :74), R-K=-1 (std +2), K-K=7 (std 5, :84), N-L=0 (std -3), Q-F=0 (std -3). Rows for L and K are partly swapped/mixed. Comment at :61-62 claims BLOSUM62.
- Local/global: both exist as DP modes (sec 5); the SW local score (:248-263) uses gap open -10 (state change) / extend -1.
- Terminal gaps: mode-dependent, see sec 5.

## 2. Ensemble
- None. Not in the code.

## 3. Consistency transformation
- Dead code. `make_consistency` (:216-224) builds sets of residue pairs aligned in pairwise local alignments, and pscore adds `2.0*hit/(occ_a*occ_b)*sparse` when `g_cons` is non-null (:110-120). `g_cons` is initialised to nullptr (:68), never assigned, and `make_consistency` is never called (main :471-485). So no consistency transformation runs. Rounds, weights, cutoffs: not in the code.

## 4. Guide tree
- Pair distance (progressive():279-290): k-mer part dk = 1 - Jaccard(set of hashed 3-mers) + 0.04*min(2,|ln(len_a/len_b)|); dk=1.0 if either seq < 3 residues (:231-243).
- Local part used when N<=40 (all pairs) or dk<0.88 (N>40): sim=clamp(SW/(4*sqrt(len_a*len_b)),0,0.95); word=max(0,1-dk); d = 1-(0.82*sim+0.18*word) (:264-274,281-289). Otherwise d=dk.
- Linkage: UPGMA (unweighted pair-group average over leaf pairs on the original matrix) (:303-306). NJ branch exists, nj_guide=false and never set true (:277,297-301,475).
- Sequence weights: not in the code (all columns count every sequence equally).

## 5. Progressive alignment
- Column score pscore (:98-122), integer after llround: z/(occ_a*occ_b)*sparse*2 + bonus - 2*column_gaps; z = sum over residue pairs of count_i*count_j*sub; sparse=sqrt(fa*fb), fa=occ_a/nrows; bonus = 3.0*sparse if most frequent residue index equal; column_gaps=fa(1-fb)+(1-fa)fb. Empty column -> 0.
- Gap costs (:124-129): open = round(-9.0*f*2.0) = -18f, extend = round(-1.0*f*2.0) = -2f, f = occupancy of the column that faces the gap. First gap residue costs the open value only.
- 3-state affine DP, modes (:131-136,136-214): 0 global (terminal gaps pay open+extend, chained); 1 overlap (free terminal gaps); 2 local core with free prefix/suffix (scores clipped at 0). Used: singleton+singleton pair -> mode 1, or mode 2 if |ln(len ratio)| > 0.45; any profile with >1 row -> mode 0 (:309-311).
- No normalisation by profile size beyond occupancy.

## 6. Refinement
- refine_single(p,2) (:481): needs >=4 rows (:345); up to 2 passes; for each sequence: remove, re-align singleton to rest with mode 0 and mode 1, keep better by alignment_score, accept only if strictly > current score (:344-376). Stop when a pass changes nothing (:374).
- alignment_score (:328-340): per column SP sum of sub over residue pairs, minus 2*(n-occ)*occ for gapped columns (no open/extend distinction).
- refine_splits(p,0) is called with 0 rounds (:482) = off. Code (:390-414): hashed balanced bipartitions, accept if score improves, n>=6.

## 7. Large inputs
- N<=40: SW for all pairs; N>40: SW only for pairs with dk<0.88 (:281-288). Center-star only if N<=20 (:476). Refinement skipped if N<4. No sampling, no size cap, no memory guard; merge DP allocates 3 int + 3 uchar arrays of (n+1)(m+1) (:139-141); pscore is O(26^2) per cell.

## 8. Special techniques
- Center-star alternative (N<=20): centre = sequence with max total pairwise SW score; each sequence mode-2 aligned to centre; unpaired residues kept as insertion tracks (:420-462). Chosen over the progressive result only if alignment_score(cs) > alignment_score(progressive) (:476-480). Ties keep progressive.
- Hybrid guide distance (k-mer Jaccard + SW, weights 0.82/0.18) (sec 4).
- Local-core merge for first remote pair (mode 2) (sec 5).
- Consensus bonus +3.0*sparse for identical column modes (:106-107).
- Not in the code: posterior flattening, profile second pass, anchors, weights.

## 9. Build / run
- `bash tool/build.sh`: `g++ -O3 -std=c++17 -DNDEBUG -static-libstdc++ -static-libgcc main.cpp -o aligner` (build.sh:4).
- `bash tool/run.sh in.fasta out.afa 8` -> `aligner in out threads` (run.sh:8). Threads argument is required by `set -u` (:2,8) but ignored by main (:471-485: only argv[1], argv[2]). Builds on first run if aligner missing (:5-7). Output wrapped at 80 (:468). Header name cut at first space, tab or comma (:44).

## 10. README vs code
- README bullets (average-linkage tree from k-mer plus selected SW; affine occupancy-weighted profile merge; centre-star for <=20; up to two score-improving leave-one-out passes) all match code.
- README/flow figures do not mention: corrupted substitution table, dead consistency code, hashed-split refinement being disabled (0 rounds), integer rounding of scores, modes 1/2 for pair merges.
- No NOTES.md, so no other claims to check.
