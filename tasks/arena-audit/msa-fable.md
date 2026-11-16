# msa-fable source audit (tool/msa.cpp, 968 lines; build.sh, run.sh; NO NOTES.md exists)
All refs are tool/msa.cpp unless stated. Read completely.

## 1. Pair scoring and posterior model(s)
- One model by default: 5-state pair-HMM (M, X1, Y1, X2, Y2), global, standard ProbCons layout, probability space with row rescaling (246-379).
- Emission = odds ratio: p_ab = BG_a*BG_b*2^(BLOSUM62_ab*EMIT_SCALE), normalised over the 400 pairs, divided by BG_a*BG_b (107-118). EMIT_SCALE = 0.45 (88). BLOSUM62 20x20 (38-58), background BG (60-62). Unknown residue (index 20): odds 1.0 (116). Insert states emit weight 1.
- Transitions: GAP_OPEN = {0.02, 0.005} (69), GAP_EXT = {0.3965826, 0.8988758} (70), tMM = 1-2*0.02-2*0.005 = 0.95 (119), close = 1-ext (123).
- Terminal gaps: no special treatment; first row/column are ordinary insert-state chains (267-270, 286-287), end = sum of all five states at (L1,L2) (319). Global.
- Dense posterior kept if >= POST_CUTOFF*0.5 (370), then sparse if >= POST_CUTOFF = 0.01 (89, 401).

## 2. Ensemble
- Code exists but is OFF by default: PF_MODE = 0 (75, test at 390). PF_MODE 1 = mean, 2 = RMS sqrt(0.5(a^2+b^2)) of HMM and a Probalign-style partition-function model (PF_GO=11, PF_GE=1, PF_BETA=0.312, emission exp(beta*BLOSUM62), 74, 144-153); modes 3/4 pair the HMM with a second HMM (ALT_ESCALE 0.55, ALT_GO {0.012,0.008}, ALT_GE {0.4,0.9}, 77, 126-143), combine 392-395. Only reachable via command-line key=value args (755-763); run.sh passes none. Default run = single HMM.

## 3. Consistency transformation
- consistency_pair 425-494; CONSISTENCY_ITERS = 2 (93, 886).
- P'_xy = (SELF_WEIGHT*P_xy + sum_{z in Z} P_xz P_zy) / (|Z| + SELF_WEIGHT) (440, 462, 468). SELF_WEIGHT = 4.0 (414). Header comment 410 says "2 P_xy" - stale; default is 4. Z weights = 1 (Z_W = 0, 423, 449-450); NORM_MODE 0 = ProbCons division (418, 484-485).
- Intermediates: all z != x,y; if more than ZMAX = 40 (413) keep the 40 with largest sim[x][a]+sim[a][y] (896-903). sim is the pre-consistency value (872-884), not updated between rounds.
- Output cutoff POST_CUTOFF (487), clip at 1 (489). Sparse accumulate with per-row lo/hi window (434-466).

## 4. Guide tree
- sim(x,y) = (sum over rows of x of max posterior in the row) / min(L1,L2), from the initial HMM posteriors, before consistency (872-884). Not a true MEA.
- build_tree 638-683: UPGMA-style average linkage on similarity, size-weighted mean update (674-675), greedy max, first strict max (659).
- Sequence weights: none. Instead pair weight PAIRWT[x,y] = max(1e-6,sim)^PAIR_W, PAIR_W = 3.0 (423, 919-924), multiplies each posterior in the merge score (528, 532).

## 5. Progressive alignment
- progressive 685-692 recurses over the tree; align_groups 516-607: S = sum over member pairs PAIRWT*P_xy mapped to columns (521-535); DP max(diag+S, up, left) with ZERO gap penalties (536-567, comment 536). Ties prefer diagonal even when S = 0 (553-562). Row 0 / col 0 free.

## 6. Refinement
- Single pass over every tree node except the root, in node-index order (leaves then internal) (950-956), then up to REFINE_RANDOM = 100 random bipartitions, one coin flip per sequence, mt19937 seed 12345 (94, 957-963).
- Acceptance rule: NONE. Result of re-alignment replaces A unconditionally (948). Not in the code: any score-improvement test.
- Skip when (ncol1+1)*(ncol2+1) > REFINE_CELL_CAP = 2.5e8 (95, 947). Random loop stops when wall time since start > REFINE_TIME_CAP = 1500 s (96, 959); the tree-edge loop has no time check.

## 7. Large inputs
- Adaptive posterior cutoff: sample the largest nsample = max(8, 4*threads) pairs, count entries per candidate cutoff {0.01,0.015,0.02,0.03,0.05,0.08,0.12,0.2} (796), extrapolate to all cells, choose the smallest cutoff with estimate <= ENTRY_BUDGET = 60e6 (92, 801-831), prune sampled matrices (832-850). Cutoff stays 0.01 for small families.
- ZMAX = 40 intermediates (898-904); REFINE_CELL_CAP and REFINE_TIME_CAP (above). No other N or length thresholds. Dense L1*L2 buffers per pair (256, 320).

## 8. Special techniques
- Cubed-similarity pair weights in profile alignment (above); adaptive sparsity budget; optional (off) PF/ensemble modes; optional mass-based consistency normalisation NORM_MODE 1 (418, 470-485) off.
- Not in the code: posterior flattening, anchors, profile second pass, sequence weights, accept/reject refinement.

## 9. Build and run
- Build: tool/build.sh:6 `g++ -O3 -march=x86-64-v2 -fopenmp -std=c++17 -o msa msa.cpp` (fallback without -march, build.sh:7).
- Run: tool/run.sh:7 `msa IN OUT THREADS` (default threads 1, run.sh:3). main usage 729-732; optional extra key=value args 735-764; MSA_VERBOSE env for logging (102). Output FASTA wrapped at 60 columns, input order (705-725).

## 10. README vs code
- README bullets match: 0.01 cutoff, BLOSUM62 scale 0.45, 2 rounds, weight 4, up to 40 intermediates, cubed similarity, zero gap penalty, every tree edge then 100 random, 1500 s, 250 million cells.
- Code header (line 3) says "see NOTES.md": the file does not exist in the repo.
- README says "955 lines", file has 968.
- Not in README: adaptive cutoff with 60e6 budget; the unconditional (non-accepting) refinement; sim = mean row-max posterior and computed before consistency (not after); dormant PF/ensemble modes and hidden CLI parameters; stale "2 P_xy" comment.
