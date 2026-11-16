# msa-resichord (ResiChord) source audit
Source read: tool/main.cpp (289), model.hpp, gpu.cu (111), encoder.cu (132), encoder_esm.cu (57), run.sh, pipeline.sh, build.sh, NOTES.md, models/ and models_esm/ (config and cards), experiments/*.py, README.md. Refs `N` = main.cpp:N unless a file is named.

## 1. Pair scoring and posterior model
- Default = BLOSUM62 (B62 at 21-41; score/temp at 249; unknown residue -1/temp). Config defaults (44): temp 2.8, go 14, ge 0.6, go2 28, ge2 0.1, terminal 0.1, cutoff 0.005, matchpen 0, consistency 2, refine 100, intermediates 32. All scores and gap costs are divided by temp (76) so beta = 1/2.8.
- Neural mode, if ALIGN_EMBEDDINGS is set (241,252): temp 2.5, go 7, ge 0.6, go2 20, ge2 0.1, embscale 10, embbias 0.05, subscale 0 -> match = (cos - 0.05)*10/2.5 = 4*(cos-0.05) (74). Embeddings are L2-normalised per residue (233-234), so the dot product is a cosine.
- 5 states M, X, Y, U, V (short and long gaps) in log space (67-105); open/extend: X from M only (83), U/V from M with go2/ge2 (84). Global by default (ALIGN_LOCAL 0, 252). Terminal gaps cost te = terminal/temp per residue: leading (77,79), trailing j==m or i==n (81,95). M sums all 5 predecessors, no close cost (82).
- Posterior = exp(F+B-z), set to 0 if log p <= -20 (100); kept if >= cutoff 0.005 (56-58).
- GPU (gpu.cu:30-81) repeats the same recurrences with anti-diagonal ring buffers; used if ALIGN_GPU, else auto when embeddings exist or total cells > 25,000,000 (264); only compiled when nvcc exists (build.sh:4-7; main.cpp:272-274).

## 2. Ensemble
- Default: one model. Optional second matrix via ALIGN_MATRIX2 (254); posteriors combined as sum_k w_k*p_k^pw/denom, ^(1/pw) at the end, pw = ALIGN_POWER 1 (112-114; gpu.cu:82-84). Optional second embedding model concatenated with sqrt weights, ALIGN_EMBWEIGHT2 0.3 (257-258). All off by default; NOTES.md:96-98 says the second model gave little.

## 3. Consistency transformation
- cfg.consistency = 2 rounds (44, ALIGN_CONS). Per pair (189-205): d = basew*P(a,b) + sum_z w_z*P(a,z)P(z,b); divided by total = basew + sum_z w_z (198-199,202). basew = (w_a + w_b)*ALIGN_BASEWEIGHT 1.0 (198).
- Weights are tree weights (section 4), so basew is not fixed 2. Intermediates: all z, or 32 with largest sim[a][z]*sim[b][z] when N-2 > 32 (44,197; sim = first-round MEA). Output entries >= 0.005 (202, Sparse ctor 56-58). ALIGN_COVERAGE normalisation (200,202) default 0.

## 4. Guide tree
- sim = MEA/min(n,m) with zero-gap DP (106-110). Average linkage on sim (largest first, size-weighted update; 210-213). ALIGN_WEIGHTS default 2 (121): same linkage, h = 1 - best sim; each leaf of a merged cluster gets max(0, h - height)/n (124-130); weights = 0.05 + 0.95*w*n/sum (132). Mode 1: 1/(1 + sum sim^4) (122).

## 5. Progressive alignment
- Dense score sc = sum w_s*w_t*P(s,t) (172-175), NW with zero gap cost, free ends, diagonal preferred unless gap better by > 1e-7 (184-187). ALIGN_PROFILE_GO default 0 (177), ALIGN_MATCHPEN 0, ALIGN_GEOMETRIC 0 (171,176). Above ALIGN_DENSE_LIMIT 40,000,000 cells uses a sparse max-weight chain (170,147-164).

## 6. Refinement
- 100 iterations (44), rng seed 314159 (218), stop after unchanged > max(12, 2n) (228), skipped if n < 3 (218).
- Iteration t < splits.size(): split = ids of one side of a merge (212,221); splits has 2(N-1) entries in bottom-up merge order, NOT shuffled. Afterwards: t%3 != 0: a random alignment column with 0 < non-gap rows < n, split = rows with a residue (222, ALIGN_COLREF 1); t%3 == 0: one random sequence (223). The random-bipartition branch (224) is unreachable with default settings.
- Acceptance rule: none; the merge result always replaces p (226-228).

## 7. Large inputs
- Intermediates cap 32 (N > 34); dense limit 40,000,000 cells; GPU switch at 25,000,000 total cells (264); for N >= 51 all 100 iterations use bottom-up tree splits (221), so column and singleton moves never run. run.sh:12-19: timeout 540 s if <= 34 sequences, else 3300 s (ALIGN_TIME_LIMIT overrides), then padded fallback (run.sh:22-23; main.cpp:246).

## 8. Special techniques
- Protein language model features (the core claim): ProtT5-XL half encoder, 24 layers (encoder.cu:91), hidden 1024; no layer averaging unless ENCODER_AVG_LAST (92); windows of 1536 with overlap 256, taper 128 (123). Run by pipeline.sh:9-12 only if `encoder` and `models/weights.f16` exist. ESM-2 650M (encoder_esm.cu, window 1022/overlap 192, :53) is never built by build.sh and never called by pipeline.sh.
- Not default: ALIGN_POSTPOWER (281-284), ALIGN_GEOMETRIC, ALIGN_COVERAGE, ALIGN_LOCAL, second embedding.

## 9. Build and run
- `bash tool/build.sh`: with nvcc builds gpu.o, `aligner` (-DHAVE_CUDA) and `encoder` (compute_80, sm_120; build.sh:5-7); without nvcc `g++ -O3 -std=c++17 -fopenmp -DNDEBUG main.cpp -o aligner` (build.sh:9). Run `bash tool/run.sh in.fasta out.afa threads` (run.sh:3-6) -> pipeline.sh -> `aligner in out threads` (pipeline.sh:15). Needs 3 args exactly (run.sh:3).

## 10. README/NOTES vs code
- Model weights are missing from this repository: models/ holds only MODEL_CARD.md, config.json, tokenizer_config.json; weights.f16, weights.index, tokens.txt (needed by encoder.cu:78-84 and pipeline.sh:9) are absent. NOTES.md:16-19 says the weights "are included under models/". Result: a run of this tree uses the BLOSUM62 fallback (temp 2.8, go 14). Not in the code whether the benchmarked run had them; README.md Provenance says byte identity with the benchmarked tree is unverified and mentions a 2.3 GB models folder.
- NOTES.md:44-46 lists tree, singleton and gap-column refinement; for N >= 51 only the first 100 tree splits run (221), and the 100-iteration cap leaves out column moves (222).
- NOTES.md:29 "ten times cosine minus 0.5" is 10*(cos - embbias 0.05) = 10*cos - 0.5, then divided by temp 2.5 (74,252).
- Not in README: GPU auto-switch (264), dense limit (170), no acceptance test in refinement (228), ProtT5 only in neural mode, BLOSUM62 defaults differ from the neural defaults (241 vs 44).
- Matches code: 5-state forward/backward, terminal 0.1 per residue, two consistency rounds, 32 intermediates, average linkage, zero profile gap cost, 540/3300 s limit with 34-sequence threshold.
