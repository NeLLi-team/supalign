# msa-pmsa source audit
Source read: tool/msa.cpp (670 lines, the only code file), tool/NOTES.md, tool/run.sh, tool/build.sh, README.md. Refs `N` = msa.cpp:N unless a file is named.

## 1. Pair scoring and posterior model
- Substitution: BLOSUM62 table `B62` (64-84). Joint P(a,b) = bg[a]*bg[b]*exp(lam*B62[a][b]), normalised to sum 1 (125-126); lam = log(2.0)/2.0*temp (123); temp default 0.85 from spec "0.85:1:1" (640). bg = .074,.052,.045,.054,.025,.034,.054,.074,.026,.068,.099,.058,.025,.047,.039,.057,.051,.013,.032,.073 (122).
- Emission = odds P(a,b)/(q_a q_b) with q the marginals of P (126,140). Unknown residue (code 20) gives ratio 1.0 (139,145). B->D, Z->E, J->L (148).
- Optional "evolve" by matrix power via Jacobi eigendecomposition (100-118,127-137); only if pow != 1; default pow = 1, so off.
- 5 states: M, Ix, Iy, Ix2, Iy2 (189). Global: forward starts from init[] (196,209), ends with the sum of all 5 states at (n,m) (229-230); backward starts at 1 in all states (241). No local mode.
- HP0 constants (91-93): init {0.6814756989, 8.615339902e-05, 8.615339902e-05, 0.1591759622, 0.1591759622}; open {0.0119511066, 0.0119511066, 0.008008334786, 0.008008334786}; ext {0.3965826333, 0.3965826333, 0.8988758326, 0.8988758326}. tMM = 1 - sum(open) (185); tIM = 1 - ext (188). Gap states carry no emission factor (217-220). No X<->Y transitions (217-220).
- Terminal gaps: no special terms. Leading gaps enter through init[1..4] (196,209); trailing gaps need no exit factor (229-230). So a leading long gap costs init 0.1591759622 while a trailing one costs open 0.008008334786 (derived from the lines cited).
- Gap scaling knobs: PMSA_GO multiplies open, PMSA_GE sets ext = 1-(1-ext)/ge (650-651); both default 1.0.
- Posterior kept if p >= POST_CUT = 0.01f (176,264).

## 2. Ensemble
- Default is one model (640-641, 580-582). PMSA_MODELS "temp:pow:weight,..." (640-654) allows several; then posteriors are summed as sum_k w_k*P_k / sum_k w_k, cut at 0.01 (584-596). Off by default. NOTES.md:60-63 says ensembles did not help on the synthetic sets.

## 3. Consistency transformation
- Rounds: consist_rounds = 2 (634), PMSA_CONS overrides (635). Applied to all pairs (419), using all z != a,b as intermediates; no intermediate cap, no sparsity limit except the cut below (436-448).
- Formula (430-450): P'(a,b)[i,j] = (wz_ab*P(a,b) + sum_z w_z*sum_k P(a,z)[i,k]*P(z,b)[k,j]) / (wz_ab + sum_z w_z). w_z = SEQW[z] = 1.0 by default (659).
- Direct weight: wz_ab = max(SEQW[a]+SEQW[b], DW/(1-DW) * sum_{z!=a,b} SEQW[z]) (431-432); DIRECT_W = 0.5 (414), so wz_ab = max(2, N-2) with unit weights; equals classic ProbCons at N = 4. PMSA_DW overrides (637).
- New entries kept if >= POST_CUT 0.01 (453). Each round replaces the whole library (462). Guide distances come from the pre-consistency posteriors (598-600), computed before the transform (610).

## 4. Guide tree
- Distance d = 1 - MEA/min(n,m) (598-600), MEA = zero-gap-penalty maximum-expected-accuracy DP over the sparse posterior (276-292), computed on the first-stage (pre-consistency) posterior.
- Linkage: UPGMA with size-weighted average update (469-490, update at 484); heap-free O(N^3) scan. Ties: first pair found (480).
- Sequence weights: all 1.0 (659). Optional PMSA_W=th: w_a = 1/sum_b max(0,1-dist/th), rescaled to mean 1, first pass only (604-609). Off by default.

## 5. Progressive alignment
- Profile pair is aligned by NW that maximises sum of SEQW[a]*SEQW[b]*P(a,b) over cross-profile residue pairs in the same column (308-340). Gap cost: zero for open and extension, also at the ends (325-340). Ties prefer the diagonal (336). Gap behaviour lives only in the HMM.
- Post order along the UPGMA tree (612-617).

## 6. Refinement
- 100 iterations (634, PMSA_REFINE 636), skipped if N <= 2 (619). Each iteration: random bipartition, each sequence in with prob 1/2 via `rng() & 1` (622), mt19937 seed 12345 (618); an empty side is skipped but still counts (623).
- Both sides get all-gap columns removed (378-391) and are re-aligned by the same MEA DP (626). Acceptance rule: none; result always replaces A (626). `objective()` (394-411) is never called.

## 7. Large inputs
- No thresholds in the code. All N*(N-1)/2 pairs are computed, `POST` holds N*N sparse matrices (304,569), consistency is O(N^3) (415-448). NOTES.md:54-55 reports 142 x ~2000 aa at 351 s and 8.2 GB; README.md:60: benchmark families had 4 to 142 sequences.

## 8. Special techniques
- Temperature flattening (lam scaled by 0.85, 123); NOTES.md:52-53: T=1 TC 0.469 / SP 0.693 -> T=0.85 TC 0.500 / SP 0.721 (dev/mini, 8 BAliBASE RV11 families; value from NOTES, not re-run).
- Profile-rescoring second pass (off): PMSA_PROF=alpha, one extra pipeline run with leave-one-out column frequencies mixed as (1-alpha)*freq + alpha*self (528-547, 661-667); PMSA_PROFLOG=1 uses log mixing (546,551). PMSA_PROFR sets rounds (665).
- No anchors, no posterior flattening beyond temperature, no sparsity cap per row.

## 9. Build and run
- Build: `cd tool && bash build.sh` -> `g++ -O3 -std=c++17 -pthread -o bin/pmsa msa.cpp` (build.sh:5). Run: `bash tool/run.sh in.fasta out.afa 8` (run.sh:2-3; README.md:77); binary usage `pmsa in.fasta out.afa [threads]` (632-633). Default threads 8 (21).
- run.sh retry chain: full run (run.sh:11), then PMSA_CONS=0 PMSA_REFINE=0 (run.sh:13), then gap-padded FASTA by python3 (run.sh:15-27).

## 10. README/NOTES vs code
- NOTES.md:36-40 "residues with no confident partner stay unaligned": the DP prefers the diagonal on ties (336), so residues in zero-support regions are aligned to each other.
- NOTES.md:38-39 "objective cannot decrease": true only by optimality of the DP; no check exists (626, 394-411 unused).
- README.md:80 says output order can differ; code writes input order (492-506).
- Not in README/NOTES: guide distance comes from pre-consistency posteriors (598-610); B/Z/J mapping (148); profile DP is dense (na+1)*(nb+1) with no sparse fallback (310).
- Everything else in the README/NOTES algorithm list (5-state HMM, T=0.85, 2 rounds, UPGMA, 100 splits, env knobs) matches the code.
