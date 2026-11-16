# msa-posteriorweavegpu: source audit (all of tool/src/{main.cpp,gpu.cu,dp.h,matrices.h}, tool/*.sh, NOTES.md read)
Paths relative to tool/. main.cpp = src/main.cpp. Defaults table is main.cpp:67-123.

## 1. Pair scoring / posterior models
- Model 0 = pair HMM, 5 states M,X1,Y1,X2,Y2 (dp.h:15; nI=2 main.cpp:186). Global: init at (0,0), Z read at cell (n,m) (dp.h:143,199-203). No local state.
- HMM emissions = h_beta*BLOSUM62, h_beta=1.0 (main.cpp:96,184). Matrix entries are integer scores * lambda in nats: BLOSUM62 lambda = ln2/2=0.34657 (A/A=4 -> 1.38629) (matrices.h:1,4). Emission is log-odds (not log-prob).
- HMM constants (main.cpp:97-103,188-197): h_d1=0.0119511066, h_d2=0.008008334786, h_e1=0.3965826333, h_e2=0.8988758326, h_pm=0.6814756989, h_p1=8.615339902e-05, h_p2=0.1591759622. tMM=log(1-2*d1-2*d2); tMI=log(d); tII=log(e); tIM=log(1-e).
- Terminal gaps (HMM): only long-gap extension is raised: h_eterm=0.97, tIIe[1]=log(max(0.97,e2)) (main.cpp:104,198-203). Opens and short-gap extension unchanged (h_oterm=-1, :120,204 inactive). "Terminal" = X state on column j==0||j==m, Y state on row i==0||i==n (dp.h:165,177).
- Model 1 = partition function of global affine-gap alignment, 3 states (nI=1 because p_go2=-1, main.cpp:113,218). Emission = p_beta*GONNET250, p_beta=0.87 (:107,214-216); Gonnet entries stored *ln10/10=0.23026 per unit (matrices.h:81-82). tMM=0,tIM=0 (:221-224). Gap open 4.4 nats p_go (:108,222), extension 0.2 p_ge (:109,223), terminal extension 0.05 p_geterm (:110,226); terminal open = internal (p_goterm=-1, :111,225). Init gap = -4.4 (:227).
- Models q_/r_ (BLOSUM45/80) exist but K=2 default, so unused (:68,116-119,207-208).
- Posterior = exp(fwd+bwd-Z), clipped to 1 (main.cpp:303-306; gpu.cu:73-76). Sparse cutoff 0.01 (:71).
- Residues: U->C, O->K, J->L, others -> code 22 (X) (main.cpp:128-136). Gaps stripped on read (:155).

## 2. Ensemble
- Two models, weights 0.5/0.5: mixw0=-1 -> w0=1/K (main.cpp:70,245-247). Combination = root mean square: acc = sqrt(sum_k mixw_k * P_k^2) (combine=1, :69,307-311; gpu.cu:77-81). Cells >= 0.01 kept.
- Pair MEA score (sum of ensemble posteriors on best monotone path) computed in same sweep (main.cpp:318-327; dp.h:255-267).

## 3. Consistency transformation
- P'xy(i,j) = [(wx+wy) Pxy(i,j) + sum_{z!=x,y} wz sum_k Pxz(i,k) Pzy(k,j)] / sum_all w (main.cpp:476-488; gpu.cu:363,396). All z used (no intermediate-sequence selection; loop z=0..N-1, :452). Direct-term weight = wx+wy (sequence weights, not 1).
- Output restricted to the sparsity pattern of Pxy (:478-479). Factors Pxz, Pzy < ctau=0.03*sigma skipped (:76,462,468,1140).
- Rounds: reps=2 (:72); reps1=-1 -> same, so 2 rounds before profile pass and 2 after = 4 total (:1123,1178,1238). Only if N>=3 (:1132).
- Cutoffs follow shrinkage (cscale=1): sigma*=massAfter/massBefore; threshold after pass = 0.01*sigma; in-pass floor = 0.01*sigma*0.02; sigma starts 1.0 per tree_and_consistency call (:1107,1139-1161).
- Values capped at 1.0 (:492,535).

## 4. Guide tree
- Distance d = 1 - MEA/min(len), clamped >=0 (main.cpp:1112-1113); zero-length seq -> 1.0 (:1118).
- UPGMA, size-weighted average linkage (D*ni+D*nj)/(ni+nj) (:711); node height=max(d/2, child heights) (:707). Tree rebuilt after profile pass from mea=0.5*mea1+0.5*mea2 (:1235,1238); final tree used for progressive alignment.
- Sequence weights ClustalW-style: sum over path of (height[parent]-height[node])/nleaf[node] (:720-736); wpow=1.0; normalised to mean 1; floor 0.02*mean (:738-749). N<3 -> all 1 (:723).

## 5. Progressive alignment
- Objective = maximise sum over aligned column pairs of w[x]*w[y]*Pxy (transformed posteriors); NO gap costs (gaps score 0), ties prefer diagonal (main.cpp:796,834-840). Weights used (wprof=1, :1246). Not normalised by group size. Sparse pair-score accumulation :783-815.

## 6. Refinement
- Implemented, OFF: treeref=0, refine=0 (main.cpp:77-78,1275,1289). Tree-edge splits (:1277-1287) and random bipartitions, seed=1 (:1290-1298), realigned with same DP (:1269-1274). Acceptance rule: none; result unconditionally replaces alignment (:1273), no score comparison. Only if N>=3.

## 7. Large inputs
- GPU used if sum_pairs (n+1)(m+1)*K*(1+profPasses) >= gpumin=4.0e7 (main.cpp:80,1005,1012); else CPU threads. gpu=1/0 force.
- Pair needing >60% free GPU memory -> CPU (gpu.cu:166,186); batch cap 6 GB (:168); CPU pairs with >2e8 cells run one at a time (main.cpp:1074); output cap OCAP_PER_RES=24 per residue then redo (gpu.cu:17-19; main.cpp:1042).
- GPU consistency falls back to CPU if nnz>=2^31 or memory short (main.cpp:594-595; gpu.cu:409-424). No subsampling, no N or L cap, no change of algorithm with size: not in the code.

## 8. Special techniques
- Profile second pass (prof): after 2 consistency rounds, per-residue 20-aa profile F = 3*w[x] (prof_self=3.0) on own residue + sum_y w[y]*prof_mix(1.0)*P(i,j) on partner residue; B/Z split 0.5/0.5, X/other 0.05 each (main.cpp:84-89,1183-1225). Normalised to sum 1. New emission = prof_beta(1.2) * f_x^T S f_y (prof_mode=1 average log-odds), S = each model's matrix (dp.h:125-134; main.cpp:85-86,1186-1191,1217-1222). Transitions unchanged. Pair DP rerun, new raw posteriors RMS-combined 0.5/0.5 with the raw first-pass posteriors S1 (pre-consistency) (prof_comb=2, prof_w=0.5; :83-84,1171-1176,1227-1237,397). Then tree, weights and 2 more consistency rounds. profpass=1 and N>=3 only (:1010).
- Terminal long-gap extension 0.97 (HMM) and 0.05 (PF) = terminal handling (sec. 1). Scale-following cutoff (sec. 3). Tree weights in consistency + profiles + progressive.
- adapt (length-difference gap extension) default 0 (:122,187,999).

## 9. Build / run
- `bash tool/build.sh` (nvcc -> bin/pweave, else CPU `g++ -O3 -std=c++17 -pthread -DNO_CUDA`; build.sh:16-34).
- `bash tool/run.sh in.fasta out.afa 8` (run.sh:4,14); binary: `bin/pweave in.fasta out.afa threads [key=value ...]`, env PWEAVE_OPTS (main.cpp:931-950). run.sh retries gpu=0, then writes gap-padded unaligned output (run.sh:23-27; main.cpp:919-930). `timeout 3000` (run.sh:11).

## 10. README/NOTES vs code
- NOTES claims verified in code: 2 models RMS, cutoff 0.01, UPGMA d=1-MEA/min(len), 2 cons passes, ctau 0.03, cscale, profile pass 3*w and 1.2, refinement off, GPU threshold 4e7, 0.97 / 0.05 terminal.
- README says "Align profiles on the CPU ... without iterative refinement by default": correct. README does not mention: terminal-gap constants, tree weight floor 0.02, second tree rebuild after profile pass, no-gap-cost progressive DP.
- NOTES says "GPU use ... (cells x models x passes)": code multiplies by (1+profPasses) = 2 (main.cpp:1012).
- NOTES ablation claims (TC7 tables, "tried and dropped": third/fourth model, BLOSUM45/80, adapt, second profile pass, cnorm) are backed only by dormant options in code (q_/r_ models :116-119, adapt :122, cnorm :74, profpass count :1182 loop). The results themselves are not verifiable from source.
- NOTES: "no competing aligner installed": no claim in code. Some NOTES statements (e.g. 3x consistency speed-up from ctau) are timings, not checkable from source.
