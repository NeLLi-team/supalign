# msa-cborg-ultra-high-gpu-20261114-v1 (PrismAlignGPU) source audit (tool/main.cpp 336 lines, tool/gpu.cu 55 lines; read fully; NOTES.md read)
Paths relative to tool/. README is a generic template ("Unbenchmarked candidate at release").

## 1. Pair scoring and posterior model(s)
- Default has NO pair-HMM posterior. Pair evidence = Viterbi-style semi-global affine NW with plain BLOSUM62 (24x24 incl. B,Z,X,*; main.cpp:25-49), no scaling, no temperature.
- Guide-tree pair DP: 3 states M/X/Y, open 14, ext 0.6 (first gap residue costs go, each extra ge), X<->Y transitions allowed at go; free leading and trailing gaps (best over last row/col) (gpu.cu:8-29, 49; CPU twin alignProfiles(...,14,.6) main.cpp:258).
- Anchor (library) alignments: same DP via alignProfiles with (open,ext) in {(8,0.6),(12,0.2),(14,0.2)}, each matched residue pair gets weight 2/3 per setting (makeAnchors 204-211). Summed over settings, so direct D in {2/3,4/3,2} (not an average, see 10).
- Optional forward/backward posterior pairPosterior (temp 1.5, BLOSUM62/temp, open 12 ext 0.6 over temp, cutoff p>0.003) only if env PRISM_POST>0 and N<=64; default 0 (178-199, 213-221).

## 2. Ensemble
- Three gap-parameter Viterbi alignments per ORDERED pair (i,j and j,i), weights added (main.cpp:206-211); no matrix ensemble, no posterior mixing by default.

## 3. Consistency transformation (makeAnchors 222-233)
- new(i,q) = 0.15*D(i,q) + (1.2/max(1,N)) * sum over bridges z of D(i,z)*D(z,q) (td=0.15, tc=1.2; env PRISM_TD/PRISM_TC) (222-228).
- One round. Bridges excluded if q is in the bridge's own sequence (228). Result entries kept if w>0.06, top 500 per residue (231-232).
- N>64: only the 16 highest-weight direct entries per residue are bridges (225). N<=64: all direct entries.
- Intermediate sequences are not chosen, all entries of the residue's direct list are bridges.
- Table is not symmetrised; used one-directionally (A residue -> B residue) in profileBoost (101-119).

## 4. Guide tree
- Distance d = 1 - score/min(self_i,self_j); score = best semi-global affine BLOSUM62 score (14/0.6); self = sum of BLOSUM62 diagonal (252, 259; env PRISM_DIST for other denominators).
- Pair scores from CUDA if nvcc build and GPU init works (254), else CPU only when N<=64 (256-258). N>64 without GPU: 3-mer cosine distance over 24^3 vector (K=3; 239-249).
- Linkage: UPGMA, size-weighted (274-281; NJ only via env PRISM_NJ). Sequence weights: none.

## 5. Progressive alignment (alignProfiles 120-175)
- Cell = column-average BLOSUM62 sum over residue pairs (gaps count as zero in numerator but in denominator na*nb, colScore 90-95) + ANCHOR_WEIGHT(1.0)*sum over sequence pairs of library weight (profileBoost 101-119, line 132). The boost is a SUM over pairs while colScore is an AVERAGE, so the library term grows with profile size.
- Gaps: open 12, ext 0.6 (GAPOPEN/GAPEXT line 20) scaled by gf = max(0.10,(1-gapfrac_A)(1-gapfrac_B)) of the diagonal column (96-100, 133, 135); first gap residue costs open*gf, more ext*gf; transitions X<->Y allowed at open. Free leading/trailing gaps (127-128, 138-151).
- UPGMA order (progressive 284-290).

## 6. Refinement (refine 310-322)
- Sweep: each sequence once realigned against the rest (PRISM_ROWS=1) then 4 random bipartitions (PRISM_REFINE=4; seed = N*131 + L; 331). Candidate from alignProfiles(a,b) (open 12, ext 0.6).
- Acceptance: msaObjective(candidate) > best + 1e-4 (314, 319). msaObjective (291-306): sum over sequence pairs within their span of BLOSUM62 + 1.0*library weight on exact pairs, open 12, ext 0.6 per gap column; leading/trailing outside the pair span free.
- All-gap columns are not removed in extractProfile (L kept, 308); not removed anywhere in the file.

## 7. Large inputs
- maxLen>20000 -> padded rectangular fallback, no alignment (330).
- N>64: bridges 16 (225); PRISM_POST disabled; CPU-only guide switches to 3-mer cosine (256).
- GPU: batches <=60M cells; any single pair >60M cells makes gpu_pair_scores return 0 -> CPU path (gpu.cu:34,43).
- All N(N-1) ordered pairs get 3 full O(L^2) DPs (206-211): quadratic in N with no cap (NOTES: 142 seqs 112 s).
- Any exception -> left-justified padded output (333-334).

## 8. Special techniques
- 3-parameter gap-ensemble of Viterbi paths as sparse library; transitive scoring weight 1.2/N; gap penalty scaled by neighbour-column gap fractions. Disabled by default (env): PRISM_POST posterior, PRISM_NJ, PRISM_REBUILD (MSA-distance tree rebuild, 331), PRISM_AW, PRISM_ROWS.

## 9. Build / run
- bash tool/build.sh: with nvcc -> nvcc -O3 -std=c++17 -arch=sm_120 gpu.cu; c++ -fopenmp -O3 -march=native -DPRISM_CUDA main.cpp; link -lcudart; else CPU-only c++ -fopenmp -O3 -march=native main.cpp -o prismalign.
- bash tool/run.sh in.fasta out.afa 8 -> prismalign in out threads (main 325, 4 argv). Note NOTES.md writes ./align/ paths; real dir is tool/.

## 10. README/NOTES vs code
- NOTES: "Matched residue pairs become sparse direct estimates, averaging model support": code SUMS 3 x 2/3 -> max 2.0 (210-212), not an average.
- NOTES says the consistency term is added "one times": true, but it is an unnormalised sum over sequence pairs vs averaged colScore (132), not mentioned.
- NOTES "Leading and trailing gaps are free": true; but extractProfile keeps all-gap columns (308), not mentioned.
- NOTES "at most 16 most parameter-stable intermediates": means top-16 by summed weight (225), N>64 only.
- NOTES "up to four random bipartition realignments" ok; "deterministic": seed fixed (331).
- NOTES Pair-HMM/NJ/rebuild/deep refinement are "disabled by default": confirmed (env-gated).
- README states no algorithm; builder name differs from tool name (PrismAlignGPU vs dir name).
