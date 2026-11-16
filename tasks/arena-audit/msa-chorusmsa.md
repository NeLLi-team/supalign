# msa-chorusmsa source audit (C++17/OpenMP, tool/src/*.hpp; read fully)
Paths relative to tool/src/. Everything below is from code; "not in the code" means absent.

## 1. Pair scoring and posterior model(s)
- Two posterior models per pair: a 5-state pair-HMM (3 horizons) and a 5-state Boltzmann partition function (PF). posterior.hpp:509-527 (HMM), 568-593 (PF).
- Matrix: BLOSUM62 integers model.hpp:9-30; background = LG frequencies model.hpp:33-38. lambda from bisection on [0.05,0.8], 60 iters, sum p_a p_b exp(lam S_ab)=1 (model.hpp:137-146); Sinkhorn 200 iters (153-159); Jacobi eigendecomposition (165); odds at tau = V diag(e^tau) V^T / sqrt(p_i p_j) with tau = {0.55,1.05,1.75} (model.hpp:174-189). HMM match emission = this odds ratio itself (posterior.hpp:533-535).
- 5 states M,X1,Y1,X2,Y2 plus direct X1->Y1 and X2->Y2 (posterior.hpp:263-264). Constants: d1=0.016, d2=0.0022, t_G1G1=0.74, t_X1Y1=0.02, t_G1M=1-0.74-0.5*0.02, t_G2G2=0.978, t_X2Y2=0.003, t_G2M=1-0.978-0.5*0.003 (515-527). M->M = 1 - d_sum*gx[i-1] - d_sum*gy[j-1], d_sum=0.018 (224,232).
- Per-bond gap multiplier from loop propensity 0.55*turn-0.45*KD hydrophobicity (model.hpp:130-132); kappa=0.35, mean-1 normalised, clamp [0.45,1.80] (posterior.hpp:131-154, 504-505).
- Global with exponential terminal-overhang weights: eps_over=0.9985 per unaligned end residue, eps_both=0.935 per residue when both ends overhang; tau_start=tau_end=1.0; no null model (log_z_null=-1e300) (posterior.hpp:509-513, 170-175, 233, 288-297). 0.9985^500 ~ 0.47 (my arithmetic).
- PF: beta_pf=0.36; emission exp(0.36*(0.5*(S_h1+S_h2) - 0.35)), S=ln(odds)/lam (model.hpp:203-212); gap costs in score units: G1 open -10.5, ext -0.85; X1Y1 -3.5-0.85; G2 open -17.5, ext -0.12; match diag -0.12 (posterior.hpp:576-586).
- Output posterior cutoff 0.005 (posterior.hpp:9).

## 2. Ensemble
- HMM horizons mixed: w_h = prior_h*exp(0.35*(logZ_h - max logZ)), prior = {0.20,0.45,0.35}, normalised (posterior.hpp:556-565).
- HMM/PF fusion: p = sqrt(0.60*p_hmm^2 + 0.40*p_pf^2) (posterior.hpp:613). Same weights in profile path (719-727, 779).
- N>50: horizon 1 first; run h0 only if mean row mass s1>=0.24, h2 only if s1<=0.68 (posterior.hpp:541-554; adaptive_h set at consistency.hpp:374).

## 3. Consistency transformation (consistency.hpp:21-183)
- p_xy' = (w_direct*P_xy + sum_z bw_z * sum_k P_xz(i,k) P_zy(k,j)) / (w_direct + sum_z bw_z*max(m_xz(i), m_yz(j))); w_direct = w_x + w_y (73); bw_z = 2*w_z*s_xz*s_zy (80); m = clipped row mass (posterior.hpp:26). Terms with bw*P<1e-5 skipped (137); result cutoff 0.005 (160).
- Intermediates: top max_bridges by bw: 36 if N<=50 else 24 (31, 83-87). Not iteratively chosen; sims fixed during rounds.
- Rounds: 1 round (line 400) whose output is used ONLY to build profiles (403); 1D then rebuilds lib.mat from the pre-consistency raw_upper (462-475), so that round is discarded for scoring. Final rounds: 2 (N<=65) or 1 (N>65) (484-485).
- No "credit unaligned bridge to direct pair" term exists (see 10).

## 4. Guide tree
- sim s = min(1, sum row_mass / min(Lx,Ly)) from blended posterior (consistency.hpp:385-387, 470-473), not updated by the final consistency.
- s_arch = 0.85*s + 0.15*s*(2minL/sumL); dist = 1 - s_arch (aligner.hpp:752-761).
- Linkage: merge by 0.85*d_avg + 0.15*d_min; d_avg weighted by leaf counts, d_min = min (aligner.hpp:701, 720-728).
- Sequence weights w = 1/(1+sum_z s^3), normalised to mean 1 (consistency.hpp:185-203); recomputed after SCP (483).
- Stage 2: tree2 from the first MSA: d = 1-(0.85*sm+0.15*sd), pair sim sum 0.65*P_xy(col) + 0.35*clamp(0.5+0.12*S_h1,0.1,1.2) (aligner.hpp:827-862).

## 5. Progressive alignment (aligner.hpp:65-478)
- Objective: expected accuracy: sum w_x w_y/(WA WB) * P*(2+0.015*S_h1) minus ama_gf=0.012*(unaligned mass terms) (190-191, 271-279, 59-63).
- Gaps: affine on 3 states M/GA/GB. open = 0.060*continuity*(0.4+0.6*hom)*stiff, ext = 0.002*occupancy (313,323,334,350); stiff = exp(-0.35*loopprop) mean-1, clamp [0.58,1.65] (285-303). Transitions: M from M/GA/GB; GA from M or GA; GB from M, GA or GB (376-379, 415-420).
- Terminal gaps: leading free (336-345,354); trailing: no extension cost and zero open at last row/col (305-306 arrays zero at index LA/LB; 350, 383-394, 399-410).

## 6. Refinement (aligner.hpp:827-1018)
- Restricted-partition realignment: masks = internal nodes of tree and tree2, leaf cuts (all if N<=45 else 24 least-similar), kNN cuts k=2..4 around 8 (N<=45) or 6 seeds (874-931).
- Passes: 4 if N<=45 else 2; stop if no improvement and pass>=1 (933, 1017).
- Accept only if cross objective improves by >1e-7 (951); N>45: parallel waves of `threads` masks, best gain applied, others retried serially (961-1015).
- tree2 realignment accepted if global objective > old + 1e-7, only when N<=65 (864-871).

## 7. Large inputs
- N>42: medoid election (thresh 0.65, max 2 close reps; N>75: 0.56, 1) restricts SCP pairs (consistency.hpp:409-448, 462); skip_h0 if s_init<0.25 (464).
- N>50: adaptive horizons, 24 bridges. N>65: 1 final consistency round, tree2 not realigned. N>45: wave refinement; N<=45: 4 passes. N=2 returns after pair stage (397).
- All pairs computed exactly (O(N^2 L^2)); no length threshold; stack buffer 2048 (posterior.hpp:497-500, heap beyond).

## 8. Special techniques
- SCP-HMM profile pass (consistency.hpp:205-311, posterior.hpp:636-789): per residue, counts += 1.5*w_z*p^2 for p>=0.12 (249-254); alpha=2.5/(min(3.5,max(0,neff-1))+2.5) blends empirical with spectral half-step diffusion (278-285); coemission dot-product plus structural kernel factor exp-series with gamma_s=0.055, offset -0.0020 (posterior.hpp:679-690); pairs with s<0.62 re-estimated, final = 0.35*raw + 0.65*SCP (consistency.hpp:462-465).
- Structure-like 4-channel smoothing kernel {0.12,0.22,0.32,0.22,0.12}, kappa 0.40 for profile gap mult (consistency.hpp:291, 307).

## 9. Build / run
- tool/build.sh: g++ -O3 -march=native -fno-math-errno -fno-trapping-math -funroll-loops -fopenmp -std=c++17 src/main.cpp -o chorus_msa (fallback without -march=native).
- bash tool/run.sh in.fasta out.afa 8  ->  chorus_msa in out threads (run.sh:16; main.cpp:6-15). Headers: id token only; gap chars -~.+# stripped (fasta.hpp:41-43).

## 10. README/NOTES vs code
- NOTES claims bridge-unaligned credit (1-m_xz)(1-m_yz)P_xy to direct term: not in the code (consistency.hpp:119-166 uses max(m_xz,m_yz) denominator only).
- NOTES "top-24 bridges when N>50" omits 36 for N<=50 (consistency.hpp:31).
- NOTES Stage-2 "accepted only if global objective improves" holds only for N<=65 (aligner.hpp:864); for N>65 tree2 only feeds cut masks.
- Not in README/NOTES: horizon priors 0.20/0.45/0.35; first consistency round discarded for scoring; adaptive thresholds 0.24/0.68; N>65 round cut; unweighted-by-seq-weight tree linkage.
- NOTES "near-zero penalty" for 500+ residue overhang: code gives factor ~0.47 (0.9985^500).
- No GPU, no local-alignment mode, no anchors, no k-mer stage.
