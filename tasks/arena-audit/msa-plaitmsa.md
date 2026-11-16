# msa-plaitmsa: source audit (all of tool/src/main.cpp, run.sh, build.sh, NOTES.md read)
Paths relative to tool/. All line numbers = src/main.cpp unless noted. Env knobs are `PLAIT_*` via envd() (:35-39); only defaults listed.

## 1. Pair scoring / posterior model
- Default = ONE model: double-affine pair-HMM, 5 states M,X1,Y1,X2,Y2, global, probability space (not log), double precision, rescale every SC=16 rows (:260-263,283-377). models.push_back only the HMM (:1088-1094); local, PF and 2nd-matrix models only if PLAIT_WLOCAL/WPF/MAT2FILE set (:1095-1122), defaults 0/0/unset.
- Emission odds W[a][b]=exp(beta*s*0.5*ln2)=2^(s/2) from integer BLOSUM62 half-bit scores, beta1=PLAIT_BETA1=1.0 (:150-159,1084); any non-standard residue (code 20) scores s=-0.5 against everything (:157,92). Insert emissions = 1 (NOTES; code uses no insert emission).
- Constants (:1088-1091): o1=0.0119511066 e1=0.3965826333 o2=0.008008334786 e2=0.8988758326 iM=0.6814756989 i1=8.615339902e-05 i2=0.1591759622; tMM=1-2*o1-2*o2, tIM=1-e (:213-215).
- Termination: endM=iM; endI=i*tIM/o ("symmetric end", PLAIT_ENDSYM=1) so trailing gap costs same as leading (:216-223). Final Z (:381). No other terminal-gap handling in the HMM.
- Posterior = fwd*bwd/Z clipped to [0,1], float (:488-497). Stored sparse at cutoff 0.005 (PLAIT_CUTOFF, :1125,550-570), both orientations (:1306-1308).

## 2. Ensemble
- None by default (single model; models.size()==1 path :1189-1190). If more models were enabled: RMS, P=sqrt(sum_k (w_k/sum w) P_k^2) (:1193-1198), w[0]=PLAIT_WGLOBAL=1.0 (:1123-1124). Dormant.

## 3. Consistency transformation
- Formula: P'xy(i,j) = [selfW*(wx+wy)*Pxy + sum_{z!=x,y} wz sum_k Pxz(i,k) Pzy(k,j)] / (sum_all w + (selfW-1)(wx+wy)); selfW=1.0 so direct weight = wx+wy and denominator = sum of all weights (:965-966,975-976,978-998,1013). All z used, no intermediate selection (:978).
- Product factors only if value >= cprod2=0.015 (PLAIT_CPROD2; both factors; cprod=0) (:932-956,991,1149-1150). Direct term and output keep >= cutoff 0.005 (output kept if sum >= cutoff, capped 1: :999-1016). Output is NOT restricted to Pxy's sparsity (dense accumulator n*m per thread, :962,1011-1016).
- Rounds: PLAIT_CONS=2, only if N>2 (:1126,1419). Jacobi update: all new matrices computed from old, then swapped (:958-1025).
- Reliability-weighted intermediates (crel) exist, default off (:1170,1414-1418).

## 4. Guide tree
- Distance (PLAIT_DIST=1): d = 1 - sum(P^2)/sum(P) over dense posterior matrix, i.e. 1 - posterior-weighted mean posterior (:1298); computed on unflattened posteriors (:1269-1302 before flatten :1351-1376). Alt (DIST=0) = 1-MEA/min(n,m), off (:1270-1273).
- UPGMA, size-weighted average, height=max(best/2, child heights) (:601-648, 634,639). Tree built once after posteriors+flatten (:1411).
- Weights: ClustalW branch-sharing, normalised to mean 1, no floor, N<3 -> 1 (:651-671,1412). Used in consistency (cx.w) and profile DP (pw=w, PLAIT_PW=2, :1461-1462).

## 5. Progressive alignment
- Per join: S[i][j]=sum_{x in A,y in B} pw_x pw_y P'xy (pcut=0) (:696-731,1148). 3-state (M,X,Y) affine DP (:733-830).
- Gap open per column = gapOpen*sc*occ(col)*W_other, gapExt=0.0 (PLAIT_GO=0.2, PLAIT_GE=0.0; :740-760,1145-1146), occ=weighted column occupancy, W_other = total weight of other group. sc = mean over all ordered pairs of per-row max P' (<=1), PLAIT_GOADAPT=1 (:1441-1459).
- Terminal gaps free: leading via init (Xc[0]=0, Yp[j]=0 :773,781), trailing via o=e=0 at j==LB / i==LA (:800,813).
- freeMatch=1: a match with S<=0 is allowed at zero cost (instead of NEG) (:798,1152).
- Output scaled sum; no normalisation by group size.

## 6. Refinement
- PLAIT_REFINE default 0 = off (:1136,1504). If on: tree-edge splits (leaf = leave-one-out, internal), then random bipartitions (rmode=7; xorshift seed 0x9E3779B97F4A7C15), realign with alignProfiles, always accepted, no score test (:1513-1543).

## 7. Large inputs
- N>600: consReps=0, cutoff>=0.05; N>250: consReps<=1, cutoff>=0.02 (:1129-1135). If stored nnz > 250e6 (PLAIT_NZLIMIT): cutoff*=2 up to 6 times and cprod2=max(cprod2,2*cutoff) (:1377-1409). No change in algorithm otherwise. Forward matrix (n+1)(m+2) doubles per thread (:265). Threads capped at 64 (:1061).

## 8. Special techniques
- Posterior flattening (the one distinctive step): sm=mean_pairs(1-d); gamma=1-flatMax*fn*fs, flatMax=0.4 (PLAIT_FLAT), fn=clamp((20-N)/8,0,1), fs=clamp((0.75-sm)/0.15,0,1); every stored val replaced by powf(val,gamma), BEFORE tree and consistency (:1171-1172,1354-1375). Gamma=0.6 for N<=12 and sm<=0.6; =1 for N>=20 or sm>=0.75. PLAIT_SHARP overrides gamma. Applied once, after sparsify at 0.005, no renormalisation. (Inference: with gamma 0.6, 0.005^0.6=0.041 > cprod2 0.015, so all stored entries enter products.)
- Symmetric termination (sec 1), occupancy-scaled gap-open profile DP with zero-cost unsupported matches (sec 5).
- Profile-emission re-estimation (PLAIT_PROF rounds, partner-excluded neighbour profiles, PLAIT_ALPHA=1, PLAIT_PMIX) exists, default 0 = off (:1167-1168,1200-1268,1313-1338). NOTES says it was worse on Pfam.

## 9. Build / run
- `sh tool/build.sh` -> bin/plaitmsa and bin/plaitmsa_avx2: `g++ -O3 -std=c++17 -pthread -fno-math-errno -fno-trapping-math` (+`-mavx2 -mfma`) (build.sh:9-11).
- `sh tool/run.sh in.fasta out.afa 8` -> exec binary `in out threads` (default 1) (run.sh:8-12; main :1054-1060). Output wrapped at 80 columns, input order, headers unchanged (:1039-1048).

## 10. README/NOTES vs code
- README bullets all match defaults (double-affine HMM, UPGMA, 2 rounds reduced/disabled for large N, refinement off, AVX2 selection).
- main.cpp header comments (:5-10) are stale: say "several models mixed", "expected-accuracy distances", refinement step; defaults use one model, 1-sum(P^2)/sum(P) distance, refinement off.
- README does not name: posterior flattening gamma rule, symmetric-termination trick, zero-extension/zero-cost-unsupported-match profile DP, 0.015 product threshold, 250/600 sequence guards (guards are named in README only as "reduced or disabled").
- NOTES "Things that did not help" (local, PF, profile emissions, crel, BLOSUM45/50/80 mix, sharpening) correspond to dormant code paths (:1095-1122,1170,1167,1171); results not checkable from source. NOTES refinement-off claim matches :1136.
