# msa-latticealign: source audit (all of tool/aligner.cpp (219 lines, dense one-liners), NOTES.md, run.sh, build.sh read)
Paths relative to tool/. Line numbers = aligner.cpp unless noted. Params via getenv `param()` (:64), defaults listed.

## 1. Pair scoring / posterior model
- Single 3-state (a=match, b=gap-in-y, c=gap-in-x) global affine pair model in log space with interpolated log-add table (step 0.004, 4001 entries) (:65-66,68,80-92). No local mode.
- Emission = BLOSUM62 integer score * ALIGN_SCALE=0.30 (log-odds, e^(0.30*s); insert emission 0); unknown residue (code 20) = -0.20 unscaled (:78-79). Optional BLOSUM45 mix ALIGN_B45=0 (dormant) (:78-79).
- Transitions (variant 0): op=ALIGN_OPEN=0.02, mm=log(1-2*op)=log 0.96, open=log 0.02, ext=ALIGN_EXT=0.75 (log), close=log(1-ext)=log 0.25 used for gap->match from both gap states (:78,82). No X<->Y transition.
- Terminal gaps: both open AND extension = ALIGN_TERM=-0.08 (log) when X-gap at column j==0||j==m or Y-gap at i==0||i==n (:78,83-84,90-91). No end-state: Z = lse3 of the three states at (n,m); start = state a at (0,0) (:77,86).
- Variant 1 (second model): ext=ALIGN_EXT2=0.95, terminal=ALIGN_TERM2=-0.02, same open 0.02 (:78).
- Posterior kept if > log(0.005), stored as sparse rows (:94).
- Pair with n*m > 100,000,000: no DP, one placeholder entry per row at j=i*m/n with p=0.6 (:71-75).

## 2. Ensemble
- Only for pairs with |len_x - len_y| > 150 and n*m <= 1e8: arithmetic blend p = 0.5*P_variant0 + 0.5*P_variant1, entries >= 0.005 kept (blend(p,q,.5f)) (:97-105,198). All other pairs: variant 0 only. Not RMS.

## 3. Consistency transformation
- Rounds: ALIGN_CONS default 2 (:203). Jacobi: new matrices computed from old, then assigned and transposed (:116,134).
- P'ab(i,j) = [2*Pab(i,j) + sum_{z in S(a,b)} w_z sum_k Paz(i,k) Pzb(k,j)] / (2 + sum_{z in S} w_z), keep >= 0.005 (:125-131). Direct-term weight = 2 (constant), not wa+wb.
- Intermediate selection: candidates z != a,b ranked by min(sim[a][z], sim[b][z]) * sqrt(w_z); take all if N<=24 else top 12 (:121-123). sim is the fixed raw-posterior similarity (sec 4), not updated between rounds.
- No cutoff on factors in products (all stored entries). Output not restricted to Pab pattern (dense n*m accumulator) (:124,131). Pair skipped (kept unchanged) if n*m > 30,000,000 (:120). Rows pruned afterwards (sec 7).

## 4. Guide tree and weights
- Similarity sim[i][j] = sum of posterior match probabilities / min(len_i,len_j) (from raw, pre-consistency, post-prune posteriors) (:198). ident = identity-weighted posterior mass / total mass, identity only for code<20 (:198).
- Linkage: no tree structure built; repeatedly merge the live pair of clusters with highest average pairwise sim (UPGMA-style average linkage on similarity), O(N^3) loop (:206).
- Sequence weights (not tree-based): w_i = 1/(1 + #{j: ident[i][j] >= 0.85}), then rescaled to mean 1; ALIGN_IDCUTOFF=0.85 (:199-201).

## 5. Progressive alignment
- Column score sc = sum_{x in A,y in B} P(res_x,res_y) w_x w_y / (W_A*W_B) - ALIGN_OFFSET(0), i.e. weighted mean posterior in [0,1] (:157-162).
- 3-state DP; match state takes max of previous states, no closing cost; gap OPEN cost ALIGN_GAP=0.08 per gap opening, extension cost 0; terminal gaps free (cost 0 when j==0||j==m or i==0||i==n) (:163-170). Unsupported columns match at score 0 freely.
- Fallback if n*m (columns) > 60,000,000: proportional-position interleave, no DP (:143-156).

## 6. Refinement
- ALIGN_REFINE default 2 passes (:210). Each pass: order of all non-root tree nodes (2N-2 splits, leaves = leave-one-out and internal nodes), shuffled by LCG state=1234567+pass*987 (:212-214); if N>40 only the first 24 (:215). Each split: subset(out, mask) for both sides, drop all-gap columns, re-merge with mergeprof (:216,178-185). Acceptance rule: none, always replaces alignment (:216).

## 7. Large inputs
- N>40: row_limit=32 posterior entries per row (top by prob) (:191,107-112). Always row_limit=min(row_limit, max(4, 16e9/(16*N*total_len))) (:193). Applies to pair posteriors (:198) and consistency output (:132).
- Threads: min(requested, max(1, min(8, 8e9/(24*(L1+1)*(L2+1))))) from two longest lengths (:194-195).
- Pair n*m >1e8 placeholder, >1e8 no blend, >3e7 no consistency, >6e7 merge fallback (:71,120,143,198). N>40: refinement limited to 24 splits (:215). Intermediates capped at 12 for N>24 (:123).

## 8. Special techniques
- Identity-neighbourhood sequence weights (not ClustalW).
- Intermediate selection by min-similarity*sqrt(weight) (a form of top-k consistency).
- Length-difference blend of a high-extension (0.95) / low terminal (-0.02) model (sec 2).
- No posterior flattening, no profile re-scoring pass, no anchors: not in the code.

## 9. Build / run
- `sh tool/build.sh`: `g++ -static-libstdc++ -static-libgcc -O3 -std=c++17 -fopenmp aligner.cpp -o aligner` (build.sh:4).
- `sh tool/run.sh in.fasta out.afa 8` -> `aligner in out threads` (default 1) (run.sh:5; main :187). Output unwrapped, input order, original residue case (:218).

## 10. README/NOTES vs code
- README bullets all match code: blend only above 150 length difference, consistency skipped above 30M, refinement 2 passes without improvement test, fallbacks at 100M/60M.
- NOTES match code for 0.30, 0.02/0.75, 0.95 ext, 0.005, 85% identity weights, 24/12 intermediates, 32 entries/row, 24 splits.
- Not in README/NOTES: direct-term weight 2; sim-based intermediate ranking formula (min(sim)*sqrt(w)); gap penalty 0.08 numeric value and zero extension; terminal -0.08/-0.02 are log values applied per terminal residue to both open and extend; unknown residue -0.20 unscaled; thread cap formula; zero-cost unsupported matches.
- NOTES "deterministic refinement ... guide-tree edges" accurate, but split order is a shuffled LCG order, and with N>40 only 24 randomly ordered splits are used, not the 24 largest.
- NOTES lists many experiment scripts (experiment-*.py); not in tool/, not checkable.
