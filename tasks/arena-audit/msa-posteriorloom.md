# msa-posteriorloom (PosteriorLoom) source audit
Source read: tool/protea.cpp (621 lines, the only code file), tool/run.sh, tool/build.sh, README.md. No NOTES.md exists. Refs `N` = protea.cpp:N unless a file is named.

## 1. Pair scoring and posterior model
- 3-state global pair HMM (M, X, Y) in log space, doubles (210-296). Joint emission lq[x][y] = log(bg_x*bg_y*2^(B62/2) / z), z = sum over the 20x20 table (221-225), i.e. lambda = ln2/2, no temperature. Gap states emit log bg (222, 247-248). Unknown residue: log 0.05 (223), pair with unknown = lp[x]+lp[y] (226).
- bg = .074,.052,.045,.054,.025,.034,.054,.074,.026,.068,.099,.058,.025,.047,.039,.057,.051,.013,.032,.073 (211-214).
- Transitions (231-233): MM 0.94, MX 0.03, MY 0.03, XM 0.25, XX 0.75, YM 0.25, YY 0.75. No X<->Y. Start in M at (0,0) (240); end = log-sum of the 3 states at (n,m) (253). Terminal gaps use the same transitions as internal gaps (no terminal terms).
- Posterior kept if log p > log(0.01) (278).
- Local Smith-Waterman (Viterbi) path, 170-205: integer BLOSUM62, unknown -1 (183), gap open 10 (first gap residue) and extension 1 (178, 180); best cell anywhere (189). Local-path residue pairs get posterior max(p, 0.55) (289-292), and are added even if the HMM posterior was below 0.01.

## 2. Ensemble
- No model ensemble. The only combination: HMM posterior is raised to at least 0.55 where the local Viterbi path aligns the pair (291). Not an average.

## 3. Consistency transformation
- One round only (`relax_library_once`, one call at 371; 298-342).
- Formula: P'(x,y)[i,j] = (3*P(x,y)[i,j] + sum_z sum_k P(x,z)[i,k]*P(z,y)[k,j]) / (3 + paths); direct weight 3.0 (311, 334); products below 0.0005 skipped (331); output kept if >= 0.01 (338). No sequence weights. paths = number of z with both P(x,z) and P(y,z) non-empty (318-319).
- Intermediates: every other sequence with both library entries present (313-318). n <= 40: all pairs exist (348-349). n > 40: library holds only the union of each sequence's 14 nearest neighbours by composition distance (350-360), so x,y get an intermediate only where both links exist; pairs without a direct entry stay empty (303).

## 4. Guide tree
- Initial distance (553-558): d = 1 - dot(sig_i, sig_j)*(0.80 + 0.20*lr), lr = min len/max len; sig = 6-class reduced alphabet (112-121), bigram counts weight 0.35 plus trigram counts weight 1.0, L2-normalised (123-137).
- After the library: if posterior mass of a pair > 1, d = 0.6*d + 0.4*(1 - sum p[identical residues]/sum p) (563-571). The library pairs are chosen with the composition-only d (360).
- Linkage: average over all leaf pairs recomputed every merge (587-593) = UPGMA. The tree is built on the blended d (601) and each merge is aligned at once (594).
- Sequence weights (573-580): w_i = 1/sum_j exp(-0.5*d_ij^2/0.15^2) (j = i contributes 1), scaled to mean 1. Used for column frequencies (148-151) and pair evidence weights (391); not used in consistency (311) or in the refinement objective (515-524).

## 5. Progressive alignment
- Global affine 3-state DP over profile columns (374-497). Cell score (437-445): s = sum_x f_A[x]*pssm_B[x] (BLOSUM62 expectation, 402-408; frequencies weight/total over all rows, 144-159) - 0.65*(nongap_A*(1-nongap_B) + nongap_B*(1-nongap_A)) + 0.50*nongap_A*nongap_B + 18.0*evidence/evidence_pairs. Evidence = sum over residue pairs of the library posterior * w_u*w_v for sequence pairs (u in A, v in B) that meet at this node (386-398); evidence_pairs = sum of w_u*w_v over pairs with a non-empty library entry (392).
- Gaps (412, 450-460): GO = -6.0, GE = -0.50, TG = -0.15. Internal open (GO+GE)*occ, extension GE*occ, occ = max(0.15, nongap fraction of the skipped column). Trailing gap (j == m or i == n): TG*occ per column, no open. Leading gap: TG per column, no occupancy (422, 434). X from M or Y at open cost, Y from M or X (453, 459). No free end gaps.

## 6. Refinement
- Skipped if N < 3 (527). Rounds: 20 if N <= 40 else 8 (528). Each round: random bipartition, side = bit 31 of an xorshift32 (seed 0x9e3779b9 ^ N*2654435761u; 530, 535-536), forced non-empty (538); both sides projected, all-gap columns removed (499-513); realigned with the same profile DP (540).
- Accept only if posterior_objective(trial) > best + 1e-5 (541-542). Objective = sum of library posteriors of residue pairs in the same column, unweighted (515-524); the library includes the 0.55-floored SW pairs.

## 7. Large inputs
- n > 40: library restricted to 14 nearest neighbours per sequence (352), refinement 8 rounds (528). Memory: dense doubles (n+1)*(m+1) per pair HMM (238), dense float n*m evidence per merge (381). Tree build comment: cheap for n <= 142 (585-586). No time limits.

## 8. Special techniques
- Floor of 0.55 for local Viterbi pairs (291); posterior-identity blended distance (570); density-based sequence weights, sigma 0.15 (576); evidence weight 18.0 (445) dominating BLOSUM expectation; refinement objective uses the relaxed library. No anchors, no second pass, no sequence-to-profile re-estimation.

## 9. Build and run
- `bash tool/build.sh` -> `c++ -O3 -DNDEBUG -std=c++17 -fopenmp -march=native -static-libstdc++ -static-libgcc protea.cpp -o protea` (build.sh:5-6). `bash tool/run.sh in.fasta out.afa threads` (run.sh:4-10) -> `protea in out threads` (608-615); threads set OpenMP (609-612). `-march=native` ties the binary to the build machine.
- FASTA: '-', '.', '~', '+', '#' stripped, letters upper-cased (87-88); whole header line kept (79, 104); output in input order, width 80 (102-106).

## 10. README vs code
- README bullets match: BLOSUM62 pair-HMM posteriors, local alignment paths, one relaxation pass, average-linkage merge using substitution, gap and match evidence, refinement kept only on objective gain.
- Not in README: library thinning to 14 neighbours at n > 40 (350-360); 20 vs 8 refinement rounds (528); floor value 0.55 (291); direct weight 3 (311); distance blend 0.6/0.4 (570); evidence weight 18 (445); density weights (574-580); terminal gap constant TG -0.15 (412).
- Nothing in the README claims behaviour that is absent from the code.
