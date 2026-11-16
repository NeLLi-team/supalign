# msa-petalalign source audit (tool/msa.cpp, 728 lines; NOTES.md 105 lines; build.sh, run.sh)
All refs are tool/msa.cpp unless stated. Read completely, plus tool/NOTES.md.

## 1. Pair scoring and posterior model(s)
- No posterior model, no pair-HMM, no probabilities. Each pair gets ONE hard global Gotoh alignment (pairwise_library 513-557, via align_profiles with one-hot profiles, 520-533), 3 DP states M/X/Y (246-336).
- Scoring: BLOSUM62 integer half-bit table kBlosum (36-57), used unscaled; symbol X (index 20) scores -1 against everything (59, 78). gOpen = -12.0 (60), gExt = -1.0 (61): a gap run of length k costs 12 + (k-1) (first gap column uses open, later ones ext: 309-313, 325-329; same in sp_score 184). Gap transitions X<->Y allowed at the open cost (309, 325).
- Terminal gaps free: leading X/Y initialised to 0 (306, 322), end cell chosen over last row and last column (338-355), trailing overhang padded (360-361).
- Output of the library: gPartner[x*N+y][r] = matched residue of y or -1 (66-68, 530-549). Global (not local).

## 2. Ensemble
- Not in the code. One scoring function, one library of N(N-1)/2 hard alignments.

## 3. Consistency transformation
- Not a probabilistic transformation. A hard-match library bonus is added to the profile-profile DP (merge_alns 397-473). For a column pair (ca, cb): bonus = number of sequence pairs (a in A, b in B) whose pairwise alignment matches the two residues (+1, 428) plus triangle terms.
- DP match score = column SP score + gLambda * bonus, gLambda = 2.0 (64, 298).
- Triangles: for third sequence z, if x(r) ~ z(t) ~ y(s) in the library, bonus += gMu = 0.5 (70, 433-436); DP multiplies by lambda, so effective weights are direct 2.0 and triangle 1.0 per match. NOTES.md says "mu (= 0.5)" and does not state the extra lambda factor.
- Rounds: one level only (no iteration, no transformation of the library). Triangles are on during the progressive pass only (gUseTri = true at 698) and off in refinement unless env MSA_REFTRI is set (722).
- Intermediates z: tri_set = every step-th input index, step = max(1, N/gTriZ), gTriZ = 30 (69, 417-420), chosen by index, not similarity. For N <= 59 step is 1, so all sequences are used (N=142 gives step 4, 36 sequences). NOTES.md "Up to 30 ... (evenly spaced)" is inexact.
- No sparsity cutoffs (bonus is a dense m*n array, 408).

## 4. Guide tree
- Distance: d = 1 - sum_k min(c_x[k], c_y[k]) / min(n_x, n_y) over 3-mers of the 20-letter alphabet (kmer_distances 476-510, called with K=3 at 694; k-mers with unknown residues skipped 489-491).
- Linkage: UPGMA, size-weighted average (599-600), pick min distance, first strict (584). Node order: leaves 0..N-1, internal N..2N-2 (564-608).
- Sequence weights: none. NOTES.md says Henikoff weights were tried and dropped; the code has no weight code. Header comment (line 4) says "identity distances", stale: code uses 3-mer sharing.

## 5. Progressive alignment
- Nodes merged in index order (711-715) with align_profiles. Column score = sum over all residue pairs between the two columns of BLOSUM62 (PA table 250-256, 297); plus library bonus (above). Exact cross-group sum-of-pairs.
- Gap model: affine per profile row. openX = nrows^gAlpha * gOpen, ext = nrows^gAlpha * gExt, gAlpha = 1.0 (63, 269-271), so cost scales with the number of rows in the profile that receives the gap column. Free terminal gaps (above). 3-state Gotoh with traceback.

## 6. Refinement
- refine 612-651: for every non-root node including leaves (619-620), take leaves-below vs rest, drop all-gap columns (637-638), realign with merge_alns (library bonus on, triangles off, 639), accept only if objective(cand) > cur + 1e-6 (643).
- Objective = sp_score (BLOSUM62 SP over columns + gOpen + gExt*(len-1) per internal gap run, terminal runs free, 155-189) + gLambda * library_score (count of co-aligned pairs that match the library, 194-219) (222-226).
- Rounds: 3 (674), env MSA_ROUNDS; stop early if a round has no improvement (649); stop when elapsed > gBudget = 240 s (62, 621-624; clock starts at process start 664). Runs only if N >= 3 (723). Sequential.

## 7. Large inputs
- No size thresholds. Only the 240 s refinement budget (62). Cost O(N^2 L^2) for the library (all pairs, threads over pairs, 552-556); library stored as N^2 int vectors (516); library_score is O(N^2 L) per call. NOTES.md says the tuning families had <= 14 sequences and alpha, triangle cap and time budget are not validated for 142 (NOTES.md "Tuning").

## 8. Special techniques
- Hard pairwise-alignment library with triangle bonus (T-Coffee-like but unweighted by identity); free terminal gaps; exact SP objective with accept/reject refinement over tree edges. 
- Not in the code: posteriors, flattening, anchors, profile second pass, sequence weights, multiple scoring models.

## 9. Build and run
- Build: tool/build.sh:8 `g++ -O3 -std=c++17 -Wall -pthread -static-libstdc++ -static-libgcc -o msa msa.cpp`.
- Run: tool/run.sh:8 `msa IN OUT ${3:-8}` (default 8 threads in run.sh; the binary itself defaults to 1, 692). Env overrides MSA_GO, MSA_GE, MSA_ALPHA, MSA_LAMBDA, MSA_ROUNDS, MSA_TRIZ, MSA_MU, MSA_REFTRI, MSA_VERBOSE (670-675, 695-696, 722).

## 10. README / NOTES vs code
- README bullets match code (3-mer UPGMA, all-pair alignments, three-state DP, accept only gains, up to 3 passes, no third-sequence bonuses in refinement).
- Residue map: NOTES.md and the comment at 85 say B maps to D; code maps 'B' to index 2, which in kOrder "ARNDCQEGHILKMFPSTWYV" is N (85, 31). Z->Q, J->I, U->C, O->K are as stated.
- NOTES "Triangles add mu (= 0.5)": code multiplies by lambda too (298), net 1.0.
- NOTES "Up to 30 third sequences": up to N-2 when N <= 59 (418-419).
- Header comment (line 4) "identity distances": code uses 3-mer fractional sharing.
- README says 694 lines, file has 728.
- Tuning claims in NOTES.md (lambda 0/1/2/3, mu, gap sweeps, TC numbers) are from the author's runs; not checkable from code.
