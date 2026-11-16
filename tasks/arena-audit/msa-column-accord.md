# msa-column-accord source audit (C++17/OpenMP, tool/align.cpp 983 lines + matrices.h; python/json files are dev-only)
Paths relative to tool/. Read: align.cpp, matrices.h fully; check.cpp/stress.py/devtest.py/preflight.py skimmed (dev checks); NOTES.md, README.md, design_card.md.

## 1. Pair scoring and posterior model(s)
- 3-state affine pair-HMM (M,X,Y), global end-to-end, Boltzmann paths, forward/backward in log space (align.cpp:361-463). Optional long-gap states LX,LY make 5 states (363-421). X<->Y direct transitions: not in the code.
- Score unit = half-bit; scale = ln2/2 = 0.34657359028 / temperature(ALIGN_TEMP=1.0) applied to emissions and all gap costs (372-377; Options 60).
- Matrices: BLOSUM62 (35-55), BLOSUM45 (matrices.h:4-25, x2/3 at align.cpp:106), Gonnet (matrices.h:28-, x0.02302585093/0.34657359028 at 109). Each converted to a reversible kernel: q=bg_i bg_j exp(S*ln2/2), symmetric balance iteration 100x (114-123), kernel=q*bal_i*bal_j/bg_i (125); powers interpolated: result = (1-frac)*K^whole + frac*K^(whole+1) (127-133); score = ln(result/bg_j)/(ln2/2) (134). Background list at line 112 (Robinson-like, normalised). Unknown residue score -0.5 (105).
- Powers: BLOSUM62 1.8 (Options 67), BLOSUM45 1.2 (151), Gonnet 1.0 (152).
- Gap costs (half-bit): BLOSUM62 open 11.0 ext 0.8; BLOSUM45 open 8.8 (=11*0.8) ext 0.8 plus long-gap open 22 ext 0.08; Gonnet open 13.2 (=11*1.2) ext 0.8 (Options 61; 149-157, ensemble=5 default Options 77). Gap of length L = open+(L-1)*ext (412-413).
- Terminal gaps: open 2.0, ext 0.1 in every model (Options 62; 400,403,405,411,433-436).
- Long-gap states only internal (clx j<m, cly i<n: 415-416).
- Posterior kept if > 0.005 (Options 63; 448), top 128 per row (rowlimit, 96,191-197).

## 2. Ensemble
- Equal-weight arithmetic mean of the 3 model posteriors: row[j] += p/parts.size(); keep if >=0.005 (align.cpp:556-566). Weights 1/3 each, not tuned at runtime.
- Dense pairs >100M cells (DENSE_CELLS 30) use only models.front() (anchored_posterior 533).

## 3. Consistency transformation (relax_posteriors 588-659)
- p'_ab(i,j) = [2*P_ab(i,j) + sum_k c_k * sum_u P_ak(i,u) P_kb(u,j)] / (2 + sum_k c_k), c_k = seqweight[k]*max(min(sim(a,k),sim(b,k)),0.01)^2 (605-606, 633). Direct weight 2.0 (ALIGN_CWEIGHT is the exponent 2.0, direct "2" hard-coded at 605,615).
- Intermediates: up to 32 by min-similarity (ALIGN_INTER, Options 90; 603). Rounds: 2 (ALIGN_CONS=2; 963). Normalisation by one global denominator, no coverage correction.
- Sparsity: cutoff 0.005, rowlimit 128 or smaller for big families (280); consistency disabled if (4+8*rowlimit)*N*totalres > 4.5e9 (281).
- Similarities are the pair-stage values and are NOT updated between rounds (updated only if reduced_pairs or ALIGN_REBUILD_TREE, 964-967).
- After rounds: p <- p^0.75 (ALIGN_PP, Options 69; 968).
- Optional ALIGN_CMAX (strongest-bridge mix) default 0 (75, 634-652).

## 4. Guide tree
- Similarity = expected-accuracy of best monotone chain / min(n,m) (posterior_similarity 467-493), after ensemble average, before consistency.
- Linkage: average linkage on similarity by cluster size, merge max similarity (progressive 833-847).
- Sequence weights: average-linkage tree on similarity, height=(1-sim)*0.5, fair-proportion branch lengths per leaf, ^0.5, normalised to sum N, floor 1e-4 (compute_weights 202-222; weightpower Options 68). Computed once before consistency (945); not recomputed after it.

## 5. Progressive alignment (align_profiles 750-830)
- Column score = sum_{a in A, b in B} w_a w_b P'(a,b) (posterior^0.75), no substitution-matrix term in the default (profilemix=0, 781).
- Gaps: open = 0.05*W_A*W_B (profilegap Options 70; 798), extension 0 (profileextend Options 71; 808-809); same flat cost for both directions; free at the last row/column (807-809 j==m / i==n) and free leading gaps (799-801).
- Above 25M cells (or ALIGN_SPARSE_PROFILE) a Fenwick-tree weighted-chain DP replaces the rectangle: open cost 0.05*Wa*Wb on non-diagonal transitions, free on same diagonal (687-748, 752).

## 6. Refinement (refine 864-879)
- Bipartition re-alignment, 60 steps (ALIGN_REFINE=60): tree splits (children of every merge, sorted by min(size,N-size) descending, 844-845,866), then each singleton, then random bipartitions (mt19937 seed 19680701; 865, 870-872).
- Acceptance rule: NONE. p = align_profiles(a,b) replaces the alignment unconditionally (876). Time stop: runtime_budget 480 s if N<=34 else 3000 s (926; 868).
- All-gap columns removed per half (subset 852-862). For N>=62 all 60 steps are tree splits.

## 7. Large inputs (choose_pair_jobs 276-336, main 918-983)
- rowlimit = min(128, max(2, 1.7e9/(8*N*totalres))) (280).
- total cells * models > 5e9*threads/8 -> single BLOSUM62 model with long gap 26/0.08 (286-288).
- total cells > pairbudget(8e9)*threads/8 and N>8 -> reduced pairs: 4-mer words in 6-class alphabet (291-301), 2-12 landmarks (304) + 2*anchors nearest neighbours (305,320-325); other pairs get empty posteriors, filled by consistency; guide similarities recomputed (964-967).
- Pair rectangle >100M cells -> 5-mer seed chain anchoring (498-546; support>=25 over window -8..+12; anchors >=32 apart; seeds with >32 hits ignored).
- Time guards: pair stage stops at 0.6*budget, consistency loop at 0.8*budget (937, 963). bad_alloc -> residue-preserving padded output (974-980).

## 8. Special techniques
- Matrix-power interpolation of the evolutionary distance per model (see 1), posterior sharpening exponent 0.75, parallel long-gap state for the BLOSUM45/Gonnet members (the default ensemble=5 gives long gap only to BLOSUM45; Gonnet none, 154-155).
- Optional, OFF by default: secondary-structure propensity emission ALIGN_SS=0 (78,392-396), reprofile second pass ALIGN_REPROFILE=0 (85,946-962; profile emission 379-389), profile substitution mix ALIGN_PMIX=0, matchcut, gapstyle=0, ALIGN_REBUILD_TREE=0, canonical sort ALIGN_SORT=0.

## 9. Build / run
- bash tool/build.sh : g++ -O3 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -DNDEBUG align.cpp -o aligner
- bash tool/run.sh in.fasta out.afa 8 -> ./aligner in out threads (run.sh; main 920 requires exactly 4 argv). Env ALIGN_* override all constants.

## 10. README/NOTES vs code
- NOTES text matches code on ensemble table, 2 consistency rounds, 32 intermediates, 0.75 exponent, 60 refinement steps, 0.05 profile gap, free terminal gaps.
- NOTES says "Refine ... split/rejoin steps" and "Check output"; it states no acceptance test, and the code has none (unconditional replace, 876). Design card also says "unconditionally".
- NOTES: "Direct evidence has weight 2" ok; weight c_k uses min(sim)^2 (ok). Not mentioned: weights fixed before consistency; similarities not updated between rounds.
- NOTES says dense limit 100M cells with 5-mer seeds; code anchors use only model[0], never the ensemble (533).
- README "Refine up to 60 times within the runtime budget" ok (budget 480/3000 s not stated).
- Optional off-by-default features exist in source (NOTES line 97 says so).
