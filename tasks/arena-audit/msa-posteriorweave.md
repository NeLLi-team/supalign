# msa-posteriorweave source audit (tool/msa.cpp, 1203 lines; build.sh, run.sh; no NOTES.md)
All refs are tool/msa.cpp unless stated. Read completely.

## 1. Pair scoring and posterior model(s)
- Three models per pair, all forward-backward in log space with a 65536-entry LSE interpolation table (152-184). compute_pairwise_posterior 223-631.
- Model 1 global partition function, 3 states (M, X, Y), Gonnet250 matrix GONNET (53-75, X row/col = 0): beta=0.20 (252), pf_go=-19*beta (253), pf_ge=-1*beta (254), pf_term_go=0 (255), pf_term_ge=0.85*pf_ge (256); score = beta*GONNET (280). 250-360.
- Model 2 pair-HMM, 5 states (M, X1, Y1, X2, Y2; two affine gap pairs), BLOSUM62 (79-101): lambda=0.3176, sub_offset=0.15 (364-365), d1=0.019931 e1=0.79433, d2=0.003081 e2=0.89880 (366-367), tMM=log(1-2d1-2d2) (368), open_k = log(d_k)+log(1-e_k)-tMM (371-372), emission = tMM+lambda*BLOSUM62+0.15 (379). hmm_term_go=0 (373), hmm_term_ge=0.85*log(e2) (374). 362-529.
- Model 3 local (Smith-Waterman) partition function, 3 states, Gonnet250: loc_beta=0.25, loc_go=-22*beta, loc_ge=-1*beta (533-535); local start via log_sum_exp(0,...) (562), Z_loc sums all M cells (564). 531-614.
- Terminal handling (models 1 and 2 only): free-ish end gaps (term_go=0, per-residue 0.85*ge) on the last row/column (269-270, 289-290, 424-438) and leading overhang init (262-264, 275, 389-391, 404); extra "double terminal overhang" path with dbl_term_go=-2.5 (245) plus ((i-1)+(j-1))*term_ge into any M cell (283-286, 418-421) and out of it (300-306, 454-459, 329, 484).
- Per-model posterior kept only if log p > -10 (352, 520, 606). Unknown residues: index 20, all-zero matrix row/col (47, 74, 100); B,Z,J,U,O mapped to D,E,L,C,K (42-46).

## 2. Ensemble
- Pooling is weighted root-mean-square: p2 += w*p^2 per model (354, 522, 608) with w_pf=0.40, w_hmm=0.40, w_loc=0.20 (242-244); final p = sqrtf(p2), kept if p2 >= 0.01^2 (616-628). Weights sum to 1; no extra normalisation.
- Pair expected accuracy ea = compute_pairwise_mea(...) on the pooled sparse matrix (630); MEA DP is gap-free best chain divided by min(Lx,Ly) (194-216).

## 3. Consistency transformation
- consistency_transform 636-728, called 2 rounds (998-1007). Identity diagonal reset after each round (1000-1006).
- Direct term weight: w_xy = 1.5*(w_x+w_y)*max(0.01,E_xy)^0.75 (645, 675-676). self_scale=1.5, bridge_pow=0.75 (644-645).
- Bridge weight for every z != x,y (all N-2, no subset selection): w_z * (sqrt(E_xz*E_zy))^0.75, E floored at 0.01 (681-688). Result = (w_xy*P_xy + sum_z wz*P_xz*P_zy) / (w_xy + sum wz), clipped at 1 (690-691, 696-714).
- Sparsity cutoff 0.01 on output (646, 716). Input sparsity 0.01 (616).
- E (ea) is NOT recomputed between the two rounds: it is the step-1 value passed in at 999. w = sequence weights (below).

## 4. Guide tree
- Sequence weights: w_i = 1/max(1, sum_j E_ij^3) over raw pre-consistency E, including j=i with E=1 (986-995).
- Distance: similarity = pair MEA score recomputed on the consistency-transformed posteriors (1009-1017).
- Linkage: greedy agglomeration on max similarity, first strict max (1041-1051). Update new_e = best_e * 0.5*(cea[a][k]+cea[b][k]) (1064): unweighted mean of the two rows multiplied by the merge similarity. Not UPGMA by size.

## 5. Progressive alignment
- Merge along that order (1074-1076). align_profiles 747-930: column score S[ca][cb] = sum over seq pairs w_x*w_y*P_xy (779-844), sum-of-pairs from the pairwise posteriors, not profile-profile.
- DP is MEA with ZERO gap penalties (846 comment; dp init 0, 849-877); a diagonal step is allowed only if m_score > 0 (870). No terminal-gap distinction.

## 6. Refinement
- Bipartition re-alignment of two groups with the same align_profiles; accept only if new cross-group DP score > old cross score (sum of S over originally co-aligned column pairs) + 1e-6 (880-891, 1137-1140).
- Passes: (a) tree subsets x 2 passes (1145-1151; subsets are N singletons + internal clusters, full set excluded 1058-1059); (b) 100 random bipartitions, mt19937 seed 42, coin flip per sequence (1154-1169); (c) one leave-one-out pass over all N (1172-1176). No convergence loop.
- Score used is the consistency-transformed posterior, not a re-estimated one.

## 7. Large inputs
- No thresholds on N or length. Dense N*N vector of sparse matrices (957), all N(N-1)/2 pair DPs with full Lx*Ly float arrays (239-248), all-N bridges per pair (681). parallel S build only when nA*nB >= 64 (796). README says 4-142 seqs tested.

## 8. Special techniques
- Local + global + HMM ensemble with terminal overhang states (above); LSE lookup table (152-184); frozen-E weights; match-only-if-positive score (870); gap characters (-~.+#) stripped from input (109-111, 135).
- Not in the code: posterior flattening, anchors, profile second pass, sequence-count-based mode switching.

## 9. Build and run
- Build: tool/build.sh:4 `g++ -O3 -march=native -funroll-loops -fopenmp -std=c++17 msa.cpp -o msa_align`.
- Run: tool/run.sh:12 `msa_align IN OUT THREADS` (threads default 8, run.sh:6); main usage 933-936. Output keeps input order (1179-1201).

## 10. README vs code
- README bullets (ensemble, 0.01 drop, 2 consistency rounds, 0.75 power, zero gap penalties, 2 passes + 100 random + leave-one-out, seed 42) all match code.
- README "1097 lines" vs 1203 physical lines (probably non-blank count; harmless).
- Not mentioned in README: terminal overhang states with dbl_term_go=-2.5 and 0.85 terminal discount; E^3 sequence weights; multiplicative best_e linkage update (1064); E frozen across rounds; match only if score > 0 (870); the two HMM gap pairs d1/e1/d2/e2.
