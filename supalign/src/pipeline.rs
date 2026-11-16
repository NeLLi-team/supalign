//! The alignment pipeline.
//!
//! Small inputs: posteriors of all pairs, consistency, guide tree, progressive
//! merge. Large inputs: the same for a core subset of representative
//! sequences, after which every other sequence is aligned to the core columns
//! through its posteriors with the nearest core sequences.

use crate::consistency::{pair_list, relax, PairTable, Relax};
use crate::embed::Embeddings;
use crate::fasta::Record;
use crate::kernels;
use crate::pairhmm::{posterior, PairModel, Workspace};
use crate::params::Params;
use crate::progressive::{align_to_columns, progressive, refine, render, Group, MergeSettings};
use crate::sparse::SparseMat;
use crate::subst::{blosum62_odds, encode, gonnet250_odds, NSYM};
use crate::tree::upgma;
use rayon::prelude::*;
use std::time::Instant;

/// Largest absolute match logit of an embedding model. With `sub_mix` at most
/// 4, the emission odds `exp(logit) * 2^(score * sub_mix / 2)` then stay
/// inside `pairhmm::EMISSION_RANGE`.
const MAX_LOGIT: f32 = 20.0;

/// Align the records and return one aligned row per record, in input order.
///
/// A record without residues gets a row of gaps. An error is returned when
/// the embeddings do not match the records.
pub fn align(
    records: &[Record],
    params: &Params,
    embeddings: Option<&Embeddings>,
) -> Result<Vec<Vec<u8>>, String> {
    if let Some(emb) = embeddings {
        // exp(logit) must stay inside the range that the pair model handles.
        let bound = emb.logit_bound(params.emb_gain, params.emb_shift);
        if bound.is_nan() || bound > MAX_LOGIT {
            return Err(format!(
                "embedding scores reach {bound}, above the limit of {MAX_LOGIT}: lower emb_gain or emb_shift"
            ));
        }
        if emb.vectors.len() != records.len() {
            return Err(format!(
                "embeddings hold {} sequences, the input {}",
                emb.vectors.len(),
                records.len()
            ));
        }
        for (index, record) in records.iter().enumerate() {
            if emb.len_of(index) != record.residues.len() {
                return Err(format!(
                    "embedding of sequence {} ({}) has {} residues, the input {}",
                    index + 1,
                    record.header,
                    emb.len_of(index),
                    record.residues.len()
                ));
            }
        }
    }
    // Empty records take no part in the alignment.
    let kept: Vec<usize> = (0..records.len())
        .filter(|&i| !records[i].residues.is_empty())
        .collect();
    if kept.len() < records.len() {
        let subset: Vec<Record> = kept.iter().map(|&i| records[i].clone()).collect();
        let sub_embeddings = embeddings.map(|emb| emb.subset(&kept));
        let aligned = if subset.is_empty() {
            Vec::new()
        } else {
            align(&subset, params, sub_embeddings.as_ref())?
        };
        let width = aligned.first().map_or(0, Vec::len);
        let mut rows = vec![vec![b'-'; width]; records.len()];
        for (row, &index) in aligned.into_iter().zip(&kept) {
            rows[index] = row;
        }
        return Ok(rows);
    }
    let n = records.len();
    let residues: Vec<&[u8]> = records.iter().map(|r| r.residues.as_slice()).collect();
    if n == 1 {
        return Ok(vec![residues[0].to_vec()]);
    }
    let codes: Vec<Vec<u8>> = residues.iter().map(|r| encode(r)).collect();
    let lens: Vec<usize> = codes.iter().map(Vec::len).collect();
    let large = n > params.whole_max;
    let scorer = Scorer::new(&codes, params, embeddings, large);
    let clock = Instant::now();
    let group = if !large {
        let ids: Vec<usize> = (0..n).collect();
        align_core(&scorer, &ids, params.absent_vote, &clock).group
    } else {
        align_large(&scorer, &lens, &clock)
    };
    report(params, &clock, "done, columns", group.ncols);
    if params.verbose {
        let seconds = |stage: usize| {
            crate::pairhmm::STAGE_NANOS[stage].load(std::sync::atomic::Ordering::Relaxed) as f64
                * 1e-9
        };
        eprintln!(
            "pair DP cpu seconds: forward {:.3}, backward {:.3}, extraction {:.3}; \
             fallbacks: {} double precision, {} log space",
            seconds(0),
            seconds(1),
            seconds(2),
            crate::pairhmm::FALLBACKS.load(std::sync::atomic::Ordering::Relaxed),
            crate::pairhmm::LOG_SPACE_FALLBACKS.load(std::sync::atomic::Ordering::Relaxed)
        );
    }
    Ok(render(&group, &residues))
}

/// Emission odds and pair posteriors for sequences addressed by input index.
pub struct Scorer<'a> {
    codes: &'a [Vec<u8>],
    params: &'a Params,
    embeddings: Option<&'a Embeddings>,
    odds: [[f32; NSYM]; NSYM],
    /// Odds of the second pair model, see `Params::gonnet_temp`.
    odds2: Option<[[f32; NSYM]; NSYM]>,
    mix_substitution: bool,
    model: PairModel,
}

impl<'a> Scorer<'a> {
    /// `large` selects the flank settings of the core-and-add mode.
    pub fn new(
        codes: &'a [Vec<u8>],
        params: &'a Params,
        embeddings: Option<&'a Embeddings>,
        large: bool,
    ) -> Self {
        let (t_ext, t_long) = if large {
            (params.large_t_ext, params.large_t_long)
        } else {
            (params.t_ext, params.t_long)
        };
        let sub_temp = if embeddings.is_some() {
            1.0 / params.sub_mix.max(1e-6)
        } else {
            params.temp
        };
        Self {
            codes,
            params,
            embeddings,
            odds: blosum62_odds(sub_temp),
            odds2: (embeddings.is_none() && params.gonnet_temp > 0.0)
                .then(|| gonnet250_odds(params.gonnet_temp)),
            mix_substitution: embeddings.is_none() || params.sub_mix > 0.0,
            model: PairModel {
                d1: params.d1,
                e1: params.e1,
                d2: params.d2,
                e2: params.e2,
                t_open: params.t_open,
                t_ext,
                t_long,
                t_long_ext: params.t_long_ext,
            },
        }
    }

    /// Posterior matrix of the pair `(x, y)`; rows are residues of `x`. With
    /// `both_models` and a second pair model, the root mean square of the
    /// posteriors of both models.
    pub fn posterior(
        &self,
        ws: &mut Workspace,
        x: usize,
        y: usize,
        both_models: bool,
    ) -> SparseMat {
        let (lx, ly) = (self.codes[x].len(), self.codes[y].len());
        let (cutoff, row_cap) = (self.params.cutoff, self.params.row_cap);
        self.fill_emissions(ws, x, y, &self.odds);
        let first = posterior(ws, lx, ly, &self.model, cutoff, row_cap).0;
        let Some(odds2) = self.odds2.as_ref().filter(|_| both_models) else {
            return first;
        };
        self.fill_emissions(ws, x, y, odds2);
        let second = posterior(ws, lx, ly, &self.model, cutoff, row_cap).0;
        SparseMat::root_mean_square(&first, &second, cutoff, row_cap)
    }

    /// Fill the emission odds of the pair `(x, y)` into the workspace.
    fn fill_emissions(&self, ws: &mut Workspace, x: usize, y: usize, odds: &[[f32; NSYM]; NSYM]) {
        let (sx, sy) = (&self.codes[x], &self.codes[y]);
        let (lx, ly) = (sx.len(), sy.len());
        let emis = ws.emissions_mut(lx, ly);
        match self.embeddings {
            Some(emb) => {
                emb.logits(x, y, self.params.emb_gain, self.params.emb_shift, emis);
                kernels::exp_in_place(emis);
            }
            None => emis.iter_mut().for_each(|v| *v = 1.0),
        }
        if self.mix_substitution {
            // Odds of every residue class against y, one row per class, so
            // that each row of the matrix needs one vector multiply.
            let mut profile = std::mem::take(&mut ws.profile);
            profile.clear();
            profile.resize(NSYM * ly, 0.0);
            for (a, row) in profile.chunks_exact_mut(ly).enumerate() {
                for (slot, &b) in row.iter_mut().zip(sy.iter()) {
                    *slot = odds[a][b as usize];
                }
            }
            let emis = ws.emissions_mut(lx, ly);
            for (i, &a) in sx.iter().enumerate() {
                let row = &profile[a as usize * ly..(a as usize + 1) * ly];
                kernels::mul_in_place(&mut emis[i * ly..(i + 1) * ly], row);
            }
            ws.profile = profile;
        }
    }

    /// A unit vector that summarises sequence `x`, for cheap similarity search:
    /// the mean residue embedding, or the dipeptide composition without embeddings.
    fn summary(&self, x: usize) -> Vec<f32> {
        let mut vector = match self.embeddings {
            Some(emb) => {
                let mut mean = vec![0.0f32; emb.dim];
                for row in emb.vectors[x].chunks_exact(emb.dim) {
                    for (m, &v) in mean.iter_mut().zip(row) {
                        *m += v;
                    }
                }
                mean
            }
            None => {
                let mut counts = vec![0.0f32; NSYM * NSYM];
                for pair in self.codes[x].windows(2) {
                    counts[pair[0] as usize * NSYM + pair[1] as usize] += 1.0;
                }
                counts
            }
        };
        let norm = vector.iter().map(|v| v * v).sum::<f32>().sqrt().max(1e-12);
        vector.iter_mut().for_each(|v| *v /= norm);
        vector
    }
}

/// A finished core alignment and its sequence weights. All indices are
/// positions in the `ids` list the core was built from.
struct Core {
    group: Group,
    weights: Vec<f32>,
}

/// Full pipeline on the sequences `ids` (input indices). `absent_vote` is the
/// vote share of third sequences that lack a region, in the consistency step.
fn align_core(scorer: &Scorer, ids: &[usize], absent_vote: f32, clock: &Instant) -> Core {
    let params = scorer.params;
    let n = ids.len();
    let lens: Vec<usize> = ids.iter().map(|&x| scorer.codes[x].len()).collect();
    if n == 1 {
        return Core {
            group: Group::leaf(0, lens[0]),
            weights: vec![1.0],
        };
    }
    let upper: Vec<SparseMat> = pair_list(n)
        .par_iter()
        .map_init(Workspace::default, |ws, &(a, b)| {
            scorer.posterior(ws, ids[a], ids[b], true)
        })
        .collect();
    let mut table = PairTable::from_upper(n, upper);
    report(params, clock, "pair posteriors, entries", table.nnz());
    let dist = distances(&table, &lens, params.dist_kind);
    let tree = upgma(n, &dist);
    let weights = if params.weight_floor < 0.0 {
        vec![1.0; n]
    } else {
        tree.weights(params.weight_floor)
    };
    let settings = Relax {
        direct: params.direct,
        factor_cutoff: params.factor_cutoff,
        cutoff: params.cutoff,
        abstain: params.abstain,
        absent_vote,
        row_cap: params.row_cap,
        witness_cap: params.witness_cap,
    };
    for _ in 0..params.rounds {
        table = relax(&table, &weights, settings, &lens);
        report(params, clock, "consistency round, entries", table.nnz());
    }
    let merge = MergeSettings {
        min_support: params.min_support,
    };
    let mut group = progressive(&tree, &table, &weights, &lens, merge);
    report(params, clock, "progressive, columns", group.ncols);
    if params.refine > 0 {
        group = refine(group, &tree, &table, &weights, merge, params.refine);
        report(params, clock, "refinement, columns", group.ncols);
    }
    Core { group, weights }
}

/// Core-and-add pipeline for more than `whole_max` sequences.
fn align_large(scorer: &Scorer, lens: &[usize], clock: &Instant) -> Group {
    let params = scorer.params;
    let n = lens.len();
    let summaries: Vec<Vec<f32>> = (0..n).into_par_iter().map(|x| scorer.summary(x)).collect();
    let farthest_first = match params.core_pick {
        0 => scorer.embeddings.is_some(),
        pick => pick == 1,
    };
    let core_ids = select_core(&summaries, lens, params.core_max, farthest_first);
    report(params, clock, "core selected, sequences", core_ids.len());
    let core = align_core(scorer, &core_ids, params.core_absent_vote, clock);

    let mut is_core = vec![false; n];
    core_ids.iter().for_each(|&x| is_core[x] = true);
    let rest: Vec<usize> = (0..n).filter(|&x| !is_core[x]).collect();
    // Column of every residue of every core member, by core position.
    let mut core_cols: Vec<&[u32]> = vec![&[]; core_ids.len()];
    for (member, cols) in core.group.members.iter().zip(&core.group.cols) {
        core_cols[*member] = cols;
    }
    let merge = MergeSettings {
        min_support: params.min_support,
    };
    let placements: Vec<Vec<Option<u32>>> = rest
        .par_iter()
        .map_init(Workspace::default, |ws, &s| {
            let hubs = nearest(&summaries[s], &summaries, &core_ids, params.add_hubs);
            let direct: Vec<SparseMat> = hubs
                .iter()
                .map(|&h| scorer.posterior(ws, s, core_ids[h], false))
                .collect();
            // Every posterior entry votes for the core column of its hub
            // residue. Only columns that receive support enter the dynamic
            // programme; `active` lists them in increasing order.
            let mut column_weight: Vec<(u32, u32, f32)> = Vec::new();
            for (mat, &h) in direct.iter().zip(&hubs) {
                // Trust a hub in proportion to how much of the sequence it aligns.
                let reach = mat.mass() / lens[s].min(lens[core_ids[h]]) as f32;
                let weight = core.weights[h] * reach;
                for i in 0..lens[s] {
                    let (js, ps) = mat.row(i);
                    for (&j, &p) in js.iter().zip(ps) {
                        column_weight.push((i as u32, core_cols[h][j as usize], weight * p));
                    }
                }
            }
            let mut active: Vec<u32> = column_weight.iter().map(|&(_, c, _)| c).collect();
            active.sort_unstable();
            active.dedup();
            let mut support = vec![0.0f32; lens[s] * active.len()];
            for &(i, column, value) in &column_weight {
                let dense = active
                    .binary_search(&column)
                    .expect("column is in the active list");
                support[i as usize * active.len() + dense] += value;
            }
            align_to_columns(&support, lens[s], active.len(), merge)
                .into_iter()
                .map(|placed| placed.map(|dense| active[dense as usize]))
                .collect()
        })
        .collect();
    report(params, clock, "sequences added", rest.len());
    assemble(&core, &core_ids, &rest, &placements, n)
}

/// Largest number of sequences that the choice of representatives compares
/// with each other; a larger family is thinned first.
const REPRESENTATIVE_POOL: usize = 2048;

/// Pick up to `count` core sequences among those not much shorter than the
/// median. The choice never uses the position of a sequence in the input;
/// ties and the order of floating-point sums can still change a pick.
///
/// `farthest_first`: the sequence closest to the mean summary first, then
/// repeatedly the one least similar to those picked. This spreads the core
/// over the family and suits summaries from a learned encoder.
///
/// Otherwise representatives by greedy facility location: each step adds the
/// sequence that raises the summed similarity of all candidates to their
/// nearest pick most. The core then follows the dense parts of the family,
/// which suits composition summaries, where outliers are often unrelated.
fn select_core(
    summaries: &[Vec<f32>],
    lens: &[usize],
    count: usize,
    farthest_first: bool,
) -> Vec<usize> {
    let n = summaries.len();
    let mut sorted = lens.to_vec();
    sorted.sort_unstable();
    let min_len = sorted[n / 2] * 3 / 4;
    let mut eligible: Vec<usize> = (0..n).filter(|&x| lens[x] >= min_len).collect();
    if eligible.len() < count {
        eligible = (0..n).collect();
    }
    let count = count.min(eligible.len());
    let mut chosen = if farthest_first {
        spread_picks(summaries, &eligible, count)
    } else {
        representative_picks(summaries, &eligible, count)
    };
    chosen.sort_unstable();
    chosen
}

fn dot(a: &[f32], b: &[f32]) -> f32 {
    a.iter().zip(b).map(|(p, q)| p * q).sum()
}

/// Farthest-first traversal that starts at the most central sequence.
fn spread_picks(summaries: &[Vec<f32>], eligible: &[usize], count: usize) -> Vec<usize> {
    let mut mean = vec![0.0f32; summaries[0].len()];
    for &x in eligible {
        for (m, &v) in mean.iter_mut().zip(&summaries[x]) {
            *m += v;
        }
    }
    let first_slot = (0..eligible.len())
        .max_by(|&a, &b| {
            dot(&summaries[eligible[a]], &mean).total_cmp(&dot(&summaries[eligible[b]], &mean))
        })
        .unwrap();
    let mut chosen = vec![eligible[first_slot]];
    let mut closest: Vec<f32> = eligible
        .iter()
        .map(|&x| dot(&summaries[x], &summaries[chosen[0]]))
        .collect();
    closest[first_slot] = f32::INFINITY;
    while chosen.len() < count {
        let (slot, _) = closest
            .iter()
            .enumerate()
            .min_by(|a, b| a.1.total_cmp(b.1))
            .unwrap();
        let pick = eligible[slot];
        chosen.push(pick);
        for (c, &x) in closest.iter_mut().zip(eligible) {
            *c = c.max(dot(&summaries[x], &summaries[pick]));
        }
        closest[slot] = f32::INFINITY;
    }
    chosen
}

/// Greedy facility location on the pairwise similarities of the candidates.
fn representative_picks(summaries: &[Vec<f32>], eligible: &[usize], count: usize) -> Vec<usize> {
    // Bound the quadratic cost for very large families. The thinning orders
    // the candidates by their similarity to the mean summary, so it does not
    // depend on the input order either.
    let pool: Vec<usize> = if eligible.len() > REPRESENTATIVE_POOL {
        let mut mean = vec![0.0f32; summaries[0].len()];
        for &x in eligible {
            for (m, &v) in mean.iter_mut().zip(&summaries[x]) {
                *m += v;
            }
        }
        let mut order = eligible.to_vec();
        order.sort_by(|&a, &b| dot(&summaries[b], &mean).total_cmp(&dot(&summaries[a], &mean)));
        (0..REPRESENTATIVE_POOL)
            .map(|k| order[k * order.len() / REPRESENTATIVE_POOL])
            .collect()
    } else {
        eligible.to_vec()
    };
    let m = pool.len();
    let pool_ref = &pool;
    let sims: Vec<f32> = (0..m)
        .into_par_iter()
        .flat_map_iter(|a| {
            (0..m).map(move |b| dot(&summaries[pool_ref[a]], &summaries[pool_ref[b]]))
        })
        .collect();
    let mut best = vec![0.0f32; m];
    let mut taken = vec![false; m];
    let mut chosen = Vec::with_capacity(count);
    for _ in 0..count.min(m) {
        let gains: Vec<f32> = (0..m)
            .into_par_iter()
            .map(|c| {
                if taken[c] {
                    return f32::NEG_INFINITY;
                }
                let row = &sims[c * m..(c + 1) * m];
                row.iter().zip(&best).map(|(&s, &b)| (s - b).max(0.0)).sum()
            })
            .collect();
        let (slot, _) = gains
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap();
        taken[slot] = true;
        chosen.push(pool[slot]);
        for (b, &s) in best.iter_mut().zip(&sims[slot * m..(slot + 1) * m]) {
            *b = b.max(s);
        }
    }
    chosen
}

/// The `count` core positions whose summaries are most similar to `query`.
fn nearest(query: &[f32], summaries: &[Vec<f32>], core_ids: &[usize], count: usize) -> Vec<usize> {
    let mut scored: Vec<(f32, usize)> = core_ids
        .iter()
        .enumerate()
        .map(|(h, &x)| {
            (
                query
                    .iter()
                    .zip(&summaries[x])
                    .map(|(p, q)| p * q)
                    .sum::<f32>(),
                h,
            )
        })
        .collect();
    scored.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
    scored.truncate(count);
    scored.into_iter().map(|(_, h)| h).collect()
}

/// Combine the core alignment with the placements of the added sequences.
/// Residues without a core column go to insert columns between core columns:
/// leading runs sit right before their first matched column, other runs right
/// after the column they follow.
fn assemble(
    core: &Core,
    core_ids: &[usize],
    rest: &[usize],
    placements: &[Vec<Option<u32>>],
    n: usize,
) -> Group {
    let ncore = core.group.ncols;
    // slot g holds inserts between core columns g-1 and g.
    let slot_runs: Vec<Vec<(usize, usize, usize)>> = placements
        .iter()
        .map(|placement| insert_runs(placement, ncore))
        .collect();
    let mut width = vec![0usize; ncore + 1];
    for runs in &slot_runs {
        let mut per_slot: std::collections::HashMap<usize, usize> = Default::default();
        for &(slot, _, len) in runs {
            *per_slot.entry(slot).or_insert(0) += len;
        }
        for (slot, len) in per_slot {
            width[slot] = width[slot].max(len);
        }
    }
    // Final position of core column c, and of the first insert column of slot g.
    let mut slot_start = vec![0u32; ncore + 1];
    let mut core_pos = vec![0u32; ncore];
    let mut next = 0u32;
    for g in 0..=ncore {
        slot_start[g] = next;
        next += width[g] as u32;
        if g < ncore {
            core_pos[g] = next;
            next += 1;
        }
    }
    let total_cols = next as usize;

    let mut members = Vec::with_capacity(n);
    let mut cols = Vec::with_capacity(n);
    for (member, member_cols) in core.group.members.iter().zip(&core.group.cols) {
        members.push(core_ids[*member]);
        cols.push(member_cols.iter().map(|&c| core_pos[c as usize]).collect());
    }
    for ((&s, placement), runs) in rest.iter().zip(placements).zip(&slot_runs) {
        let mut out = vec![0u32; placement.len()];
        for (i, column) in placement.iter().enumerate() {
            if let Some(c) = column {
                out[i] = core_pos[*c as usize];
            }
        }
        let mut offset_in_slot: std::collections::HashMap<usize, usize> = Default::default();
        for &(slot, start, len) in runs {
            let leading = placement[..start].iter().all(Option::is_none);
            let used = offset_in_slot.entry(slot).or_insert(0);
            let base = if leading {
                // Right-justify so the run touches its first matched column.
                slot_start[slot] as usize + width[slot] - len
            } else {
                slot_start[slot] as usize + *used
            };
            for k in 0..len {
                out[start + k] = (base + k) as u32;
            }
            *used += len;
        }
        members.push(s);
        cols.push(out);
    }
    Group {
        members,
        cols,
        ncols: total_cols,
    }
}

/// Runs of residues without a core column: `(slot, first residue, length)`.
fn insert_runs(placement: &[Option<u32>], ncore: usize) -> Vec<(usize, usize, usize)> {
    let mut runs = Vec::new();
    let mut i = 0;
    let mut last_matched: Option<u32> = None;
    while i < placement.len() {
        if let Some(c) = placement[i] {
            last_matched = Some(c);
            i += 1;
            continue;
        }
        let start = i;
        while i < placement.len() && placement[i].is_none() {
            i += 1;
        }
        let slot = match (last_matched, placement.get(i).copied().flatten()) {
            (None, Some(next)) => next as usize,
            (None, None) => ncore,
            (Some(prev), _) => prev as usize + 1,
        };
        runs.push((slot, start, i - start));
    }
    runs
}

/// Print a stage timing to stderr when `verbose` is set.
fn report(params: &Params, clock: &Instant, stage: &str, count: usize) {
    if params.verbose {
        eprintln!("[{:8.3} s] {stage}: {count}", clock.elapsed().as_secs_f64());
    }
}

/// Guide-tree distances from the pair posteriors.
fn distances(table: &PairTable, lens: &[usize], kind: usize) -> Vec<f32> {
    let n = table.n;
    let mut dist = vec![0.0f32; n * n];
    for x in 0..n {
        for y in x + 1..n {
            let mat = table.get(x, y);
            let similarity = if kind == 1 {
                let mass = mat.mass();
                if mass > 0.0 {
                    mat.val.iter().map(|p| p * p).sum::<f32>() / mass
                } else {
                    0.0
                }
            } else {
                mat.mass() / lens[x].min(lens[y]) as f32
            };
            let d = (1.0 - similarity).clamp(0.0, 1.0);
            dist[x * n + y] = d;
            dist[y * n + x] = d;
        }
    }
    dist
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insert_runs_assign_slots_by_neighbouring_matches() {
        // Residues: 2 leading unmatched, match col 3, 1 unmatched, match col 5, 2 trailing.
        let placement = [None, None, Some(3), None, Some(5), None, None];
        let runs = insert_runs(&placement, 8);
        assert_eq!(runs, vec![(3, 0, 2), (4, 3, 1), (6, 5, 2)]);
        assert_eq!(insert_runs(&[None, None], 8), vec![(8, 0, 2)]);
    }

    fn record(name: &str, residues: &str) -> Record {
        Record {
            header: name.to_string(),
            residues: residues.as_bytes().to_vec(),
        }
    }

    fn ungapped(row: &[u8]) -> Vec<u8> {
        row.iter().copied().filter(|&c| c != b'-').collect()
    }

    #[test]
    fn small_and_large_modes_keep_every_residue_and_align_identical_sequences() {
        let base = "MKVLAAGIVGLSLLTGCSSNAKIDQLSSDVQTLNAKVDQLSNDVNAMRSDVQAAKDDAARANQRLDNM";
        let mut records: Vec<Record> = (0..12)
            .map(|k| {
                let mut seq = base.to_string();
                // A different point substitution and a short N-terminal tail per sequence.
                seq.replace_range(10 + k..11 + k, "W");
                record(&format!("s{k}"), &format!("{}{}", &"GSHM"[..k % 4], seq))
            })
            .collect();
        records.push(record("fragment", &base[20..50]));
        for core_max in [1000, 5] {
            let params = Params {
                whole_max: core_max,
                core_max,
                add_hubs: 4,
                dist_kind: 0,
                ..Params::default()
            };
            let rows = align(&records, &params, None).unwrap();
            let width = rows[0].len();
            for (record, row) in records.iter().zip(&rows) {
                assert_eq!(row.len(), width, "ragged alignment, core_max {core_max}");
                assert_eq!(ungapped(row), record.residues, "residues changed");
            }
            // The shared residue base[30] must be in one column in all full sequences.
            let column_of = |row: &[u8], index: usize| {
                row.iter()
                    .enumerate()
                    .filter(|(_, &c)| c != b'-')
                    .nth(index)
                    .unwrap()
                    .0
            };
            let reference = column_of(&rows[0], 30);
            for (k, row) in rows.iter().take(12).enumerate() {
                assert_eq!(
                    column_of(row, 30 + k % 4),
                    reference,
                    "seq {k}, core_max {core_max}"
                );
            }
            assert_eq!(
                column_of(&rows[12], 10),
                reference,
                "fragment, core_max {core_max}"
            );
        }
    }

    #[test]
    fn core_does_not_depend_on_input_order() {
        // 60 unit vectors in a fixed pseudo-random pattern, with distinct lengths.
        let n = 60usize;
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 40) as f32 / (1u64 << 24) as f32
        };
        let summaries: Vec<Vec<f32>> = (0..n)
            .map(|_| {
                let mut v: Vec<f32> = (0..16).map(|_| next()).collect();
                let norm = v.iter().map(|x| x * x).sum::<f32>().sqrt();
                v.iter_mut().for_each(|x| *x /= norm);
                v
            })
            .collect();
        let lens: Vec<usize> = (0..n).map(|x| 200 + 3 * x).collect();
        // A fixed permutation: position `p` of the permuted input holds `order[p]`.
        let order: Vec<usize> = (0..n).map(|p| (p * 37 + 11) % n).collect();
        let permuted_summaries: Vec<Vec<f32>> =
            order.iter().map(|&x| summaries[x].clone()).collect();
        let permuted_lens: Vec<usize> = order.iter().map(|&x| lens[x]).collect();
        for farthest_first in [true, false] {
            let plain = select_core(&summaries, &lens, 12, farthest_first);
            let mut permuted: Vec<usize> =
                select_core(&permuted_summaries, &permuted_lens, 12, farthest_first)
                    .into_iter()
                    .map(|p| order[p])
                    .collect();
            permuted.sort_unstable();
            assert_eq!(plain.len(), 12);
            assert_eq!(plain, permuted, "farthest_first {farthest_first}");
        }
    }

    #[test]
    fn second_pair_model_applies_only_when_requested() {
        let codes = vec![
            encode(b"MKVLAAGIVGLSLLTGCSSNAKIDQLSSDVQTLNAKVDQ"),
            encode(b"MRILSAGLVALSMLSGCASDARIEELTSEIQSMNTRLEQ"),
        ];
        let entries = |params: &Params, both_models: bool| {
            let scorer = Scorer::new(&codes, params, None, false);
            let matrix = scorer.posterior(&mut Workspace::default(), 0, 1, both_models);
            (0..codes[0].len())
                .map(|i| {
                    let (cols, vals) = matrix.row(i);
                    (cols.to_vec(), vals.to_vec())
                })
                .collect::<Vec<_>>()
        };
        let with_second = Params::default();
        assert!(with_second.gonnet_temp > 0.0);
        let without = Params {
            gonnet_temp: 0.0,
            ..Params::default()
        };
        // Pairs of added sequences use the first model alone.
        assert_eq!(entries(&with_second, false), entries(&without, false));
        assert_eq!(entries(&without, true), entries(&without, false));
        // Core pairs combine both models.
        assert_ne!(entries(&with_second, true), entries(&without, true));
        // The fast preset turns the second model off.
        let mut fast = Params::default();
        fast.use_fast_preset();
        assert_eq!(entries(&fast, true), entries(&without, true));
    }

    #[test]
    fn empty_and_tiny_sequences_are_handled() {
        let records = vec![
            record("a", "MKVLAAGIVGLSLLTGCSS"),
            record("empty", ""),
            record("b", "MKVLAAGIVALSLLTGCSS"),
            record("one", "K"),
            record("two", "GI"),
        ];
        let rows = align(&records, &Params::default(), None).unwrap();
        let width = rows[0].len();
        for (record, row) in records.iter().zip(&rows) {
            assert_eq!(row.len(), width);
            assert_eq!(ungapped(row), record.residues);
        }
        assert!(rows[1].iter().all(|&c| c == b'-'));
        let only_empty = align(&[record("x", "")], &Params::default(), None).unwrap();
        assert_eq!(only_empty, vec![Vec::<u8>::new()]);
    }

    /// Settings that would push embedding scores out of the supported range
    /// are an error, not a silent loss of precision.
    #[test]
    fn embedding_scores_out_of_range_are_refused() {
        let records = vec![record("a", "MK"), record("b", "MR")];
        let unit = vec![1.0f32, 0.0, 0.0, 1.0];
        let embeddings = Embeddings::new(2, 12.0, 2.5, vec![unit.clone(), unit]);
        let mut params = Params::default();
        params.use_embedding_defaults();
        assert!(align(&records, &params, Some(&embeddings)).is_ok());
        params.emb_gain = 5.0;
        let refused = align(&records, &params, Some(&embeddings));
        assert!(refused.unwrap_err().contains("above the limit"));
    }
}
