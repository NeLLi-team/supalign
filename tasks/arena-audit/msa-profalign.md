# msa-profalign source audit (C++17/OpenMP, tool/src/msa.cpp 584 lines; read fully; tool/NOTES.md read)
Paths relative to tool/. Plain profile-profile progressive aligner, no probabilistic model.

## 1. Pair scoring and posterior model(s)
- No posterior/HMM/partition function anywhere in the code. Scoring is raw BLOSUM62 (table 30-51, double), unknown residue class X scores -1 (58); P_SC=1.0 scale (line 7).
- Column-pair score = sum_{a,b} p_a p_b S(a,b) via precomputed v_b = P_SC*sum_a p_a S(a,b) (Prof::finalize 126-141; dot in dpAlign 165-166). Frequencies are raw counts/ntot; pseudocount beta=P_BETA=0.0 default, so the 0.5*Q+0.5*R mixture (133) is unused by default.
- Global Gotoh DP with 3 states; gap in A column i costs open = P_GO*(P_GMIN+(1-P_GMIN)*frac_i) + ext, extension = P_GE*(0.5+0.5*frac_i); P_GO=14, P_GE=2, P_GMIN=0.30 (lines 8-11, 138-139, 168-175). First gap residue costs go+ge, further ge. GA<->GB transitions allowed at open cost (169-176).
- Terminal gaps: NOT free: leading gaps start at -(go+ge) then -ge per column (154, 157); end takes max of M/GA/GB at (m,n) with no terminal discount (184-185).

## 2. Ensemble
- Not in the code.

## 3. Consistency transformation
- Present but OFF by default: P_LIB=0 (line 17). If MSA_LIB=1: all-pairs Viterbi alignments with the same dpAlign (computeLib 234-254), keep aligned pairs with S>0 as library; cons(i,j) = sum_{pairs in clusters} S(a,b) / (members_i*members_j) (buildCons 266-300); added to cell score as P_LAM*cons, P_LAM=2.0 (166, line 16). One direct round only; no triplet/intermediate transformation (no 2-hop propagation in code). Not a probabilistic consistency; no sparsity cutoff beyond S>0.
- Default run: none.

## 4. Guide tree
- Initial distance: exact k-mer count overlap, k=4 over 20-letter alphabet; k=3 if shortest sequence<40, k=2 if <25 (kmerDist 386-420; line 390-391); d = 1 - sum_min(count)/min(n_kmers_i,n_kmers_j), floor 0.02 (414-415). Residues not in 20 letters break k-mers (398).
- Later outer rounds: d = 1 - match/(both + 0.5*partial) from best MSA, floor 0.02 (msaDist 422-441).
- Linkage: UPGMA, size-weighted average (progressive 324-383, update 366).
- Sequence weights: none (all rows weight 1; counts raw).

## 5. Progressive alignment
- Objective: sum of profile column dot-products minus per-column affine penalties (see 1). Each merge: dpAlign of two Prof, rows merged along path (347-356).
- Gap costs: P_GO=14, P_GE=2 (+ occupancy scaling). Env overrides MSA_GO, MSA_GE, MSA_GMIN (21-22).

## 6. Refinement (refine 516-536; refineSeq 486-514; refineSplit 447-484)
- Kinds: (a) each sequence realigned against profile of all others, shuffled order (mt19937 seed 12345); (b) split-half realignment on even input indices (gA, 572); (c) random half split (530-532).
- Passes: up to MSA_ROUNDS=40 rounds; stop at first round without improvement (534) or at deadline t0+MSA_TB=200 s (558, 521).
- Acceptance: strictly cand.sp > current sp (482, 512). sp = sum over columns of sum_a count_a^2 (MSA::computeSP 308-315): counts identical-residue pair mass (incl. self terms), ignores gaps and BLOSUM62, so the refinement objective differs from the DP objective.
- Outer loop: P_OUTER=3 rounds; rounds >0 rebuild the tree from best MSA distances; keep MSA with highest sp (560-577).

## 7. Large inputs
- No thresholds on sequence count or length. Only: k-mer size depends on shortest sequence (390-391); wall deadline 200 s checked between steps (558, 521-527, 561-564, 576). DP memory 1 byte per cell, full O(m*n) per merge (148). Library (if enabled) is O(N^2) full DPs (234-253).
- Nothing changes with N.

## 8. Special techniques
- Per-column gap penalty scaling by occupancy (138-139): the only non-textbook element. Best-of-3 outer rounds by sp (560-577). No anchors, no profile second pass beyond the tree rebuild, no posterior flattening.

## 9. Build / run
- sh tool/build.sh : mkdir -p bin; g++ -O3 -std=c++17 -fopenmp -o bin/profalign src/msa.cpp
- sh tool/run.sh in.fasta out.afa 8 -> bin/profalign in out threads (run.sh; main 540: needs >=4 argv, threads sets OpenMP only). Env knobs MSA_SC,GO,GE,GMIN,BETA,K,TB,OUTER,ROUNDS,LAM,LIB (19-25). Progress printed to stderr (575).

## 10. README/NOTES vs code
- README is empty prose ("Built by local/cborg-coder-ultra"); method only from NOTES.md and the flow figure.
- NOTES step 2 says "k=4 reduced to k=3/k=2 for very short sequences": matches (390-391).
- NOTES gap formula lists only GO scaling; code also scales extension by (0.5+0.5*frac) (139). NOTES omits this.
- NOTES says `qmix` background/BLOSUM mixture is part of the profile; it only acts when MSA_BETA>0 (default 0, 128-133).
- NOTES: terminal-gap behaviour not described; code charges terminal gaps like internal gaps (154,157,184-185).
- NOTES 142-sequence ~10 s / 46 MB claim: not verifiable from code.
- NOTES: consistency off by default and "did not improve TC" matches P_LIB=0.
