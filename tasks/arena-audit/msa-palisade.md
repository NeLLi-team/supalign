# msa-palisade source audit (tool/msa.cpp, 932 lines; build.sh, run.sh; no NOTES.md)
All refs are tool/msa.cpp unless stated. Read completely.

## 1. Pair scoring and posterior model(s)
- Default: ONE 5-state pair-HMM (M, X1, X2, Y1, Y2; short-indel class 1 and long-indel class 2), global, ProbCons-style scaled forward/backward (172-339). MSA_NHMM defaults to 1 (588).
- Default parameter set SET[0] = temp 2.50, d1 0.0350, e1 0.550, d2 0.0080, e2 0.930 (582-584). mm = 1-2*d1-2*d2 (182), close g_k = 1-e_k (183).
- Emission em[a][b] = 2^(BL62[a][b]/temp) / Z with Z = sum_ab BGF_a*BGF_b*2^(BL62/temp) (72-82): odds ratio normalised to mean 1 under background BGF (51-53). Unknown residue: em = 1.0 (78). BLOSUM62 20x20 (29-49). B,Z,J,U,O mapped to N,E,L,C,K (88-95).
- Terminal gaps: no special terms. Forward row 0 is an insert chain (256-259); backward last row is an insert chain (194-199); end sum equals ordinary ProbCons end. Global only.
- Per-model posterior kept if p >= 1e-4 (309); sum over models then pruned at thr (349-361).

## 2. Ensemble
- Code supports up to 4 HMM parameterisations averaged arithmetically, P = (1/n) sum_h P_h (342-363, inv=1/n at 349). Extra sets: (2.05,0.0200,0.420,0.0040,0.990), (3.10,0.0550,0.680,0.0140,0.880), (2.70,0.0120,0.300,0.0025,0.960) (585-587).
- Default n = 1 (588), so the default run is NOT an ensemble. Only enabled by env MSA_NHMM (2..4). Not a mix of different model families.

## 3. Consistency transformation
- Lines 740-808. Default P_CONSIST = 2 rounds (57); the round loop breaks if elapsed > 0.45*P_TIME = 189 s (749); rounds cut to 1 if N^3*avgL*9 > 4e11 and to 0 if > 2e12 (744-746).
- P'_xy = (wself*P_xy + sum_{z != x,y} wt_z P_xz P_zy) / (wself + sum_z wt_z), with wself = wt_x + wt_y (763-764, 774-776, 792, 798). Direct term counted as z = x and z = y with those sequences' weights. All N-2 intermediates used, no top-K, no E-based bridge weights.
- Sparsity: input threshold thr (below), output cutoff v >= thr (793, 799), clipped at 1. Dense L1*L2 accumulator per pair (761). Weights wt come from the tree (section 4). Posteriors, weights and sim are computed once before the rounds.

## 4. Guide tree
- sim(x,y) = MEA sum (gap-free best chain through the sparse posterior, 366-386) / min(Lx,Ly), from raw pre-consistency posteriors (687-690).
- upgma 392-433: average linkage, size-weighted mean (420-421), greedy max similarity (409-410). height[nn] = max((1-best)*0.5, height[children]) (415).
- Sequence weights: ClustalW-style tree weights (700-738): each leaf sums branch_length / n_leaves_under_branch (725); w = max(1e-6, acc), normalised by mean, then ^P_WEIGHT (P_WEIGHT = 0.5, line 60) and clamped to [0.15, 4.0] (734-735). Used only in consistency, not in profile scoring.

## 5. Progressive alignment
- Tree post-order (819-835); alignProfiles 447-552. Column score S = unweighted sum of P_xy over all sequence pairs (461-478); no sequence weights, no flattening.
- DP is 3-state (M, X, Y) NW with gap costs scaled by pair count np = |A|*|B| (484): go = P_GAPO*np with P_GAPO = 0.00 (61), ge = P_GAPE*np with P_GAPE = 0.045 (62). A gap column costs go+ge on opening and ge on extension (512, 516), so with go = 0 it is a linear 0.045 per sequence pair per gapped column. Terminal gaps cost the same (493-497, 503). The comment at 479-483 says terminal extensions are "essentially free": the code does not do that.

## 6. Refinement
- doSplit 845-875: project the current MSA onto two groups, drop empty columns, re-run alignProfiles, replace cur unconditionally (874). No explicit score comparison; the comment (839-842) argues the objective cannot decrease, but gap costs depend on |A|*|B| per split so it is not checked.
- Passes: tree splits = internal non-root nodes (singletons excluded, 898-904) for MSA_TREEREF = 2 passes (907-912); leave-one-out only if MSA_LOO set (default 0) and N <= 60 (913); random bipartitions P_REFINE = 200 (58) only when N >= MSA_RANDMIN = 16 (922), xorshift64 seed 88172645463325252, one coin per sequence (556-560, 925).
- Budget: stop when elapsed >= 0.9*P_TIME = 378 s (876; P_TIME = 420, 59).

## 7. Large inputs
- est = N(N-1)*avgL*3*8; threshold raised to max(thr,0.015) if est > 7.0e8, 0.03 if > 1.5e9, 0.06 if > 3.0e9 (666-670), base 0.01 (56).
- Consistency rounds cut at cost 4e11 / 2e12 and by time (744-749). Random refinement off below N=16 (922). Refinement stops at 378 s. Dense N*N sparse matrix store (672).

## 8. Special techniques
- Two gap-length classes (long class e2=0.930 absorbs terminal/large gaps); pair-count-scaled linear gap cost in profile DP; ClustalW tree weights in consistency; optional multi-HMM ensemble and env-tunable params (562-600), all env names MSA_*.
- Not in the code: posterior flattening, anchors, profile second pass, sum-of-pairs weighting, explicit accept/reject refinement.

## 9. Build and run
- Build: tool/build.sh:10-17 `g++ -O2 -std=c++17 -fopenmp -march=native -funroll-loops -o msa msa.cpp` with fallbacks (no -march; then no OpenMP).
- Run: tool/run.sh:15 `msa IN OUT THREADS` (default 1, run.sh:7); usage main 604.

## 10. README vs code
- README "How it works" bullets say "Method unknown / Source code not retained" but tool/msa.cpp is present and complete; the README is not a description of this code. README says 900 lines; file has 932.
- Not in README: everything above, in particular that the default is a single HMM, pair-scaled linear gap costs in the profile DP, tree-derived sequence weights in consistency, and the 378 s / 189 s time cutoffs that can silently drop rounds.
