# msa-threadalign: source audit (all of tool/src/msa.cpp (814 lines), tool/run.sh, tool/build.sh read; there is no NOTES.md)
Paths relative to tool/. Line numbers = src/msa.cpp. CAVEAT: README provenance says the tool/ tree hash differs from the benchmarked artifact hash, so this file may not be byte-identical to what was ranked.

## 1. Pair scoring / posterior model
- No pair HMM, no posteriors, no pairwise alignment stage in the default path: not in the code. The first alignment is progressive profile-profile DP straight from raw sequences (:785-788).
- Cell score = f_a^T B62n f_b over 21 symbols (:286-302). B62n = BLOSUM62 centred by background: B62n[x][y] = B62[x][y] - m[x] - n[y], m/n = expectations under BG (:73-94); X symbol row/col = 0. BG (:65-71) sums to 1.018, not 1.
- The B62 literal (:35-56) is not exactly BLOSUM62: 13 unordered residue pairs differ from the standard table, still symmetric (text comparison with msa-plaitmsa main.cpp:65-86): R-W -2 (std -3), G-T -1 (-2), G-W -4 (-2), H-F -2 (-1), I-W -2 (-3), L-W -1 (-2), L-Y 0 (-1), L-V 2 (1), P-P 10 (7), P-S 0 (-1), P-W -5 (-4), P-Y -2 (-3), P-V -3 (-2).
- Profile frequencies f = (count + BETA*BG)/(n_nongap + BETA), BETA=0.1, counts unweighted (:101-106,260-267).
- Global affine NW (not local). Smith-Waterman (centred BLOSUM x4, linear gap MSA_SWGAP=8) exists only in starInit, off by default (:383-417,765-767).

## 2. Ensemble
- None. Not in the code.

## 3. Consistency
- Not a consistency transformation. buildConsistency (:578-635): for sequences a<b and every OTHER sequence k, W_ab[pos_a][pos_b] += 1 for each column c where a and b both have a residue and k has a residue (:621-629, int16 saturating at 30000). It counts co-occupancy in the CURRENT MSA only; no independent pairwise evidence, no triple products, no probabilities. Header comment (:8-9) says "MUSCLE-style".
- Use in progressive: bonus grid cbgrid[col_a][col_b] += sum of W over all member pairs across the two clusters, added raw to the profile cell score, CSCL not applied there (:537-565,300). Magnitude is a count up to (n-2) per sequence pair, versus cell scores of order 1 and gap costs of 6-7.5.
- Rounds: R1=3 (MSA_R1) rebuild-from-MSA, re-tree, re-align from scratch (:108,790-797); then R2=3 refinement rounds each rebuilding W (:109,798-802).

## 4. Guide tree
- Round 0: kmerDist on raw sequences, k=2, 21 symbols (X shares symbol 20): symmetrised KL divergence of dipeptide counts with +1 pseudocount, divided by 0.5*(L_i+L_j), L=len-1 (:165-187,785). Distance 100 if a sequence has <2 residues (:172).
- Later rounds: same on the aligned rows, gap = symbol 20 (:96-99,793).
- Linkage: UPGMA, size-weighted average (:190-228). Optional star merges from centroid (MSA_STAR=0, :114-138,765,786). No sequence weights anywhere (not in the code).

## 5. Progressive alignment
- 3-state affine NW over profiles, scores truncated: H,E,F are int32_t (:311) while cell and gap penalties are float (:293,304-307), so every cell result is converted float->int32 (truncation toward zero by C++ rules; not executed). Effect: small scores and the 0.30/0.45 extension penalties are partly or fully truncated away.
- Gaps: open = GO + GC*cons, GO=6.0, GC=1.5; extend = GE + GCE*cons, GE=0.30, GCE=0.15; cons = max residue frequency of the neighbouring profile column (j-1), 0 at the start; gaps in the single-sequence side use cons 0 (:102-105,303-307). Terminal gaps are NOT free (leading E/F chains :315-328, trailing: best of H/E/F at the corner :352).

## 6. Refinement
- refineRound x R2=3: random order (mt19937 seed 12345), each sequence removed, realigned to the profile of the others (f from others with BETA/BG) plus consistency bonus scaled by CSCL=1.0 (:639-745,801). Acceptance rule: none, the new row always replaces the old one (:741). Bonus grid W is built once per round from the MSA at round start (:800).
- Residue identity: every refined row is rewritten with AAS letters or 'X' for non-standard residues (:738), so U/B/Z/etc. leave as X; readFasta uppercases everything (:157).

## 7. Large inputs
- No threshold or algorithm change by N or L (not in the code). NTHREADS=min(arg,8) (:755); threads only used in buildConsistency (:612-633,743).
- Memory: W holds sum_{a<b} len_a*len_b int16 (:594-596); DP holds 3 int32 + 1 byte per (Wa+1)(Wb+1) cell (:311-312). Consistency step O(n^3 W). Positions stored as int16_t (:236,599), so lengths or widths > 32767 are not handled. No guard.

## 8. Special techniques
- Centred BLOSUM62 so background-like columns score 0 (:73-77). Conservation-dependent gap costs (sec 5).
- Re-estimating the guide tree from the current MSA's gapped k-mers each round (:793).
- Gibbs-style single-sequence re-alignment (sec 6).
- SW-anchored star initialisation (MSA_INITSTAR=0), centroid star merge order (MSA_STAR=0): dormant (:424-481,765-766).
- No posterior flattening, no ensemble, no profile second pass in the probabilistic sense, no anchors by default.

## 9. Build / run
- `sh tool/build.sh`: `g++ -O3 -std=c++17 -pthread src/msa.cpp -o msa` (build.sh:5).
- `sh tool/run.sh in.fasta out.afa 8` -> `./msa in out threads` (run.sh:24); self-test on a 2-sequence file then rebuild if needed (run.sh:6-22). Output: input order, 60 columns per line (:807-812). Header cut at first space, comma or tab (:153).

## 10. README vs code
- README "How it works" says "Method unknown / Source code not retained" and the method list is empty, but tool/src/msa.cpp is present and fully readable. README says 810 lines; file has 814.
- README does not mention (code facts): the "consistency" is MSA co-occupancy counting, not a pairwise-posterior transformation; float->int32 truncation of DP scores; modified BLOSUM62 table; always-accept refinement; X-substitution of non-standard residues.
- Header comment claims (:1-13) "consistency-based iterative refinement", "MUSCLE-style" are generous relative to code.
