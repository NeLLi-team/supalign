# msa-sparkalign source audit (tool/engine.c 1126 lines, tool/fallback.py 212 lines; build.sh, run.sh; no NOTES.md)
Refs are tool/engine.c unless stated. Read completely, including fallback.py.

## 1. Pair scoring and posterior model(s)
- No posterior model, no probabilities. Per pair: one hard global Gotoh alignment nw_pair (494-548) and one hard Smith-Waterman local alignment sw_pair (552-615), both BLOSUM62 with GOP = -14.0, GEP = -1.0 (12-13). Global has penalised end gaps (509-510, end at M[n][m]). Unknown residue scores 0 in global (518), -1 in local (570).
- BLOSUM62 table in engine.c (30-51) is NOT standard. Compared cell by cell with the (identical) tables of the other four tools: E-M = -1 and M-E = -1 (std -2), H-V = -7 (std -3, table is asymmetric: V-H = -3), Y-W = 7 (std 2, W-Y = 2), Y-Y = -1 (std 7, self-score negative). fallback.py has the same five errors (B62S, fallback.py:6-25; GOP -11, GEP -1 at fallback.py:29).
- pid(x,y) = identical / aligned columns of the global alignment (545). Local pairs kept only if >= 10 pairs and pid_local >= 0.30 (656-658).
- Profile column score (PSP): sum over present amino acids f_i*f_j*B62, times occupancy occ_i*occ_j (222-231), frequencies weighted by Henikoff weights (below).

## 2. Ensemble
- Not in the code. Global and local pair alignments are merged as additive library weights (section 3), nothing else.

## 3. Consistency transformation
- Single extended library build_lib (617-715), no rounds. For ordered pair (x,y), residue i: candidate partner j with weight: direct global partner = max(pid_xy, 0.03) (646-647, 662), only if length ratio <= 2.5 (651-652); plus local partner += pid_local (663-671); plus for EVERY third sequence z != x,y: pid_xz*pid_zy added to j = partner_zy(partner_xz(i)) (672-686); then all weights divided by (N-1) (687). Hard alignments only, no sparsity cutoff.
- Used in the profile DP: score = PSP + WCEFF*(cons(i,j) - cons_mean) (375). cons = weighted mean of lib_w over residue pairs of the two columns (274-301); cons_mean = mean over all column pairs (353-360). WC = 6.0 (16); WCEFF = WC * clamp(0.35/(AVGPID+1e-6), 0.4, 2.0) (1071-1078), AVGPID = mean pair pid (628). Also used inside refinement (REFCONS = 1, 241, 825).
- Library exists only if N <= CONS_MAXN = 32 (17, 1054) and N^2*avgL^2 <= 1.5e9 (1060-1061); a merge falls back to PSP only if ncols_A*ncols_B > 9e6 (307). Reliability gate RELT = 0.0 (918) never fires (1066). FADE terminal fade = 0, off (239, 352).

## 4. Guide tree
- If library built (N <= 32): distance = 1 - pid of global alignment (1080-1084, PTREE = 1, 917). Otherwise 3-mer cosine distance on L2-normalised 8000-d count vectors, d = 1 - cos (841-870, KMER_K 3).
- UPGMA size-weighted average linkage, minimum distance, first strict (873-904). Outer tree rebuild from MSA identity (msa_dist 923-947) only if NOUT > 1; default NOUTER = 1 (916, 1092), so not run.
- Sequence weights: Henikoff position-based weights, w_s += 1/(r*count) per column, normalised to mean 1 (150-177); recomputed on every merged or subset profile (475, 800, 817). Used in column frequencies (194) and in the SP objective (745).

## 5. Progressive alignment
- Tree merges in order (954-959), align_profs 303-478: profile-profile Gotoh, states M/X/Y (X, Y only from M or themselves, 367-372).
- Gap open per column = GOP*(GSTACK + (1-GSTACK)*occ)*(1 - HYD*phil), GSTACK = 0.5 (15), HYD = 0.35 (242), phil = weighted fraction of residues with Kyte-Doolittle < 0 in that column (54-55, 213, 216, 342-345); extension GEP = -1 flat (346). Open cost uses the occupancy of the profile column that receives the gap (367, 371).
- Terminal gaps: FREE_ENDS = 0 by default (14), so the DP penalises end gaps (GOP+(i-1)GEP, 328-337). Header comment (line 2) says "free end gaps"; code default is off.

## 6. Refinement
- build_from_tree 950-1026. Objective sp_obj (732-766): weighted sum of B62 pairs (w_a*w_b) plus unweighted GOP per internal gap run and GEP per extra column, terminal runs free (749). So the objective treats terminal gaps as free while the DP does not.
- Accept rule: try_split replaces the alignment only if new objective > old + 1e-9 (828). Realign uses the same DP with consistency (825).
- Order: (a) single-sequence removal passes, random order, 3 passes if N <= 40 else 1 (967-983); (b) every tree edge, both children of each merge (985-1010), one pass; (c) random bipartitions: 60 if N <= 12, 30 if N <= 40, else 10; random subset size 1 + rnd()%(N-1) (1012-1022). xorshift64 seed 12345 (915, 920).

## 7. Large inputs
- N <= 32 and cells <= 1.5e9: library + consistency + pid tree. N > 32: no library, no consistency, 3-mer tree, PSP-only DP (1054-1064). Passes drop above N = 40 (967, 1012). Merge-level consistency off above 9e6 column pairs (307). No time budget. Memory N^2*MAXL ints for PART and (MAXL+1) ints for EL_ROW (621, 634). Threads argument ignored (single thread, 1030-1045).

## 8. Special techniques
- Gap open modulated by occupancy and hydrophilicity; centred consistency bonus (minus mean support); adaptive consistency weight by average pid; local SW pair added to library; length-ratio filter on global pairs; Henikoff weights.
- Not in the code: posterior probabilities, flattening, anchors, ensembles of pair models, profile second pass; outer iteration is present but off.

## 9. Build and run
- Build: tool/build.sh:4 `cc -O3 -march=native -o msa_engine engine.c -lm`.
- Run: tool/run.sh:26 `msa_engine IN TMPOUT THR` after `bash tool/run.sh IN OUT [THR default 16]` (run.sh:8); engine args after the third are KEY=VALUE (GOP, GEP, FREE, GST, SEED, WC, CONS, LOC, NOUT, PT, REFCONS, HYD, RELT, FADE; 1030-1045). If no binary and cc fails, `python3 fallback.py IN OUT` (run.sh:17-22): center-star BLOSUM62 aligner.
- Output wrapped at 80 columns, input order (1112-1122); prints final_sp_obj to stderr (1124).

## 10. README vs code
- Matches: UPGMA on pid or 3-mer cosine, library only up to 32 sequences and under a cell limit, Henikoff weights, accept-if-better refinement, fallback, single thread, input order.
- README says "BLOSUM62-like column scores": the table has five altered cells (Y-Y, Y-W, H-V, E-M, M-E), an undisclosed defect.
- Not in README: local SW pairs in the library, third-sequence triangles through all z, adaptive WCEFF, hydrophilic and occupancy gap discounts, terminal-gap inconsistency (DP penalised, objective free), dead options (RELT, FADE, NOUT).
- README says 1326 lines (engine.c 1126 + fallback.py 212 = 1338 physical).
