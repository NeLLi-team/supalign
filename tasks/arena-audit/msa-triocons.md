# msa-triocons (TrioCons) source audit
Source read: tool/aligner.cpp (586 lines), tool/matrices.hpp, tool/NOTES.md, tool/run.sh, tool/build.sh, tool/fallback.py, README.md. Refs `N` = aligner.cpp:N unless a file is named.

## 1. Pair scoring and posterior model
- Default models (557, no MSA_MATRIX/MSA_MODELS set): model A = BLOSUM45, beta 0.4, open 10, ext 0.8 (`emplace_back(2,.4,10,.8)`); model B = BLOSUM50, beta 0.35, open 14, ext 0.6 (`(1,.35,14,.6)`). Matrix switch: 1 = BLOSUM50, 2 = BLOSUM45, else B62 (57). BLOSUM45/50 are "third-bit scores scaled by 2/3" (matrices.hpp:1; BLOSUM45 at :2, BLOSUM50 at :24). BLOSUM62 `B62` (25-45) is used only if MSA_MATRIX is set to something else.
- Emission = exp(beta*(score - off)), off = MSA_OFFSET 0.0 (53,58); unknown residue score -0.5 (56). No background term; not normalised in the two main models (norm = MSA_NORMALIZE 0, 60).
- Gap weights per model (68-70): short open op = exp(-beta*go), ext ex = exp(-beta*ge); long open op2 = exp(-beta*23.0) (MSA_OPEN2), long ext ex2 = exp(-beta*0.04) (MSA_EXT2); terminal open top = exp(-beta*1.0), terminal ext tex = exp(-beta*0.03). A gap of length k weighs op*ex^(k-1) (100).
- 5 states: M, short-X, short-Y, long-X, long-Y (87,98-102). Global, double precision, row-scaled (83-148). M takes the sum of all 5 previous states with weight 1 (98). Terminal gaps: leading gaps use the long states with top/tex (90,95); trailing gaps zero the short states and use top/tex in the long states (99,101,125-126). So an end gap costs 1.0 + 0.03*(k-1) beta-units, an internal short gap 10 + 0.8*(k-1) (model A).
- Posterior cutoff MSA_CUTOFF 0.005 (559); row cap MSA_ROWCAP 80, top-80 by p (115,143).
- local_posterior (154-197) is never called (grep: only definition and wrapper).

## 2. Ensemble
- Two posterior matrices averaged with equal weight: p_t blended as (1-1/(t+1))*old + (1/(t+1))*new, so 0.5/0.5, cut at 0.005 (563-566; blend 246-255). Models are not run in the profile stage.
- Second ensemble: after the first assembly, old library and leave-one-out profile registrations are fused (section 8).

## 3. Consistency transformation
- Rounds: MSA_CONS 2 (573), then 1 more after profile registration (MSA_RCONS 1, 577) = 3 total.
- Formula (375-385): P'(x,y) = (2*P(x,y) + sum_z w_z*P(x,z)*P(z,y)) / (2 + sum_z w_z); self weight MSA_CONSELF 2.0 (375); w_z = 1 * min(sim)^0 = 1 (377; weights only if MSA_WEIGHTCONS=1, default 0; MSA_RELPOWER 0.0).
- Intermediates: all z for N <= 40; for N > 40 the 24 with highest min(sim[x,z], sim[y,z]) (367,374; MSA_INTER). N counts unique sequences (548-550).
- Sparsity: keep p >= cutoff 0.005 (385) and at most 100 per row, MSA_CONSCAP (386). Each round replaces the library (391); each round uses the previous round as input.

## 4. Guide tree
- sim = MEA/min(n,m), MEA = strict-increasing-chain DP with Fenwick tree, no gap cost (268-276; 567-568), capped at 1; computed on the ensemble posterior before consistency.
- d = max(0.0001, 1 - sim) (351); average linkage with size-weighted update (356); node height = max(best/2, child heights) (354). Alternative linkages: MSA_TREEMETHOD 1 = min, 2 = max (357); neighbor_tree: NJ on -log(max(0.001,sim)) (420-432).
- Sequence weights (363-364): each node adds max(0, h_node - h_child)/|child leaves| to every leaf below the child; divide by mean; floor 0.05. MSA_WEIGHTS default 1 (572). Used in profile alignment (289,319), alignment_score (436) and registration query weights (496); not in consistency by default.

## 5. Progressive alignment
- Column score = sum over cross pairs of w_a*w_b*P (288-289, 318-324), zero gap cost, free end gaps, diagonal preferred unless a gap is better by > 1e-10 (327-336). Above MSA_SPARSE_CELLS 2,000,000 cells an exact sparse Fenwick max-weight chain is used (316, 286-312).
- Scores are calibrated first (ScoreScope 407-419, transform_scores 394-404): p / max(0.001, rowmax_i*colmax_j)^(MSA_ROWNORM*0.5) with MSA_ROWNORM 0.5, i.e. exponent 0.25 (396,401); MSA_SCOREPOWER 1.0, MSA_PAIRNORM 0.0. Originals are restored on scope exit (416) so consistency and profile estimation see raw posteriors.

## 6. Refinement
- Attempts MSA_REFINE: 80 if N < 30 else 100 (448). Order: guide-tree nodes (leaves and internal, root excluded) shuffled (449-450), each taken twice in sequence (454); afterwards a single random sequence every 3rd attempt (455), else random half (456); seed MSA_SEED 19790531 (468).
- Accept only if new weighted pair-support > old + max(1e-7, |old|*1e-8) (304,337; old computed 291,300,326). Stop after it > 2N and stale > max(20,N) (460). Wall-clock stop at 450 s (N <= 34) or 2400 s since start (452).
- Restarts (N <= 40, MSA_RESTARTS 2, 469): complete-linkage tree (r=1), then NJ tree (r=2) (473); best alignment_score wins if > best + 1e-7 (474-475); restart time cutoff 420 s / 2300 s (472).

## 7. Large inputs
- N > 40: 24 intermediates, no restarts (367,469). N <= 34 vs > 34 only changes time cutoffs (452,472). Dense DP above 2,000,000 cells goes sparse (316). Duplicates collapsed and re-expanded (548-549,583).

## 8. Special techniques
- Leave-one-out profile re-registration (rethread_library 484-539, MSA_RETHREAD 1, 575): per sequence x, target = the 8 most similar other sequences by sim (MSA_RNEIGHBORS, 494), column residue frequencies weighted by tree weight * sim^1 (MSA_RQUERYPOWER, 496-501). Model: BLOSUM50 (MSA_RMATRIX 1), beta 0.4, open 9, ext 0.4, normalised so joint marginals equal bg (488; 60-67), offset 0.2 (MSA_ROFFSET, 487).
- Two registrations averaged 0.5/0.5 (MSA_RGRAPH 0.5; 512-526): (a) acyclic profile graph, local forward/backward, short open exp(-0.4*6) (MSA_RGRAPH_OPEN, 520), start weight occ/total (513); (b) linear global profile posterior with column-occupancy attenuated emissions v^occ and gap rates pow(op, max(0.03, occ)) (77,504-510,524).
- Fusion: registration residue-pair score = 0.5*p per direction (533-534); new p = old + 0.8*new*(1-min(1,old)) (MSA_RMIX 0.8; 262,536); then divide by max(1, rowsum, colsum) (265).
- Multi-tree restarts and best-of selection (section 6); duplicate collapse.

## 9. Build and run
- `bash tool/build.sh` -> `g++ -O3 -std=c++17 -fopenmp -DNDEBUG -static-libstdc++ -static-libgcc aligner.cpp -o aligner` (build.sh:4). `bash tool/run.sh in.fasta out.afa threads` (run.sh:5,13); builds if binary missing (run.sh:9-11); on failure python3 fallback.py pads sequences (run.sh:16).

## 10. README/NOTES vs code
- NOTES.md:30 says "each start permits 80 updates"; code counts attempts, not accepted updates (448,451,459).
- NOTES.md:7 "ambiguous residues ... neutral evidence": unknown score is -0.5, weight exp(-0.2) at beta 0.4 (56,58), neutral (1) only in the normalised profile model (66).
- Not in README/NOTES: wall-clock cutoffs 450/2400 s and 420/2300 s make output time-dependent (452,472); dead `local_posterior` (154-197); consistency uses unweighted intermediates (375,377); at N > 40 no restarts (469).
- Matches code: 2 matrices averaged, two-component gaps, 2+1 rounds, 24 intermediates above 40, 0.25 calibration, 8 neighbours, 0.8 fusion, seed 19790531.
