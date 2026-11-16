//! Consistency transformation of pairwise posteriors.
//!
//! Each pair matrix is replaced by a weighted mean of itself and of the
//! products through every third sequence: evidence that `x_i ~ z_k` and
//! `z_k ~ y_j` supports `x_i ~ y_j`.

use crate::kernels;
use crate::sparse::SparseMat;
use rayon::prelude::*;

/// All ordered pair matrices of a sequence set; `get(x, y)` has rows of `x`.
pub struct PairTable {
    pub n: usize,
    mats: Vec<SparseMat>,
}

impl PairTable {
    /// Build from the matrices of the unordered pairs `x < y`, in the order
    /// produced by `pair_list(n)`; transposes are added.
    pub fn from_upper(n: usize, upper: Vec<SparseMat>) -> Self {
        let pairs = pair_list(n);
        assert_eq!(pairs.len(), upper.len());
        let lower: Vec<SparseMat> = upper.par_iter().map(SparseMat::transpose).collect();
        let mut mats: Vec<SparseMat> = (0..n * n).map(|_| SparseMat::default()).collect();
        for ((&(x, y), up), low) in pairs.iter().zip(upper).zip(lower) {
            mats[x * n + y] = up;
            mats[y * n + x] = low;
        }
        Self { n, mats }
    }

    #[inline]
    pub fn get(&self, x: usize, y: usize) -> &SparseMat {
        &self.mats[x * self.n + y]
    }

    pub fn nnz(&self) -> usize {
        self.mats.iter().map(SparseMat::nnz).sum()
    }
}

/// The unordered pairs `(x, y)` with `x < y`, row by row.
pub fn pair_list(n: usize) -> Vec<(usize, usize)> {
    let mut pairs = Vec::with_capacity(n * n.saturating_sub(1) / 2);
    for x in 0..n {
        for y in x + 1..n {
            pairs.push((x, y));
        }
    }
    pairs
}

/// Settings of one consistency round.
#[derive(Clone, Copy, Debug)]
pub struct Relax {
    /// Weight multiplier of the direct term `P_xy` (ProbCons uses 2 with unit weights).
    pub direct: f32,
    /// Factors below this value are skipped in the products.
    pub factor_cutoff: f32,
    /// Entries below this value are dropped from the result.
    pub cutoff: f32,
    /// Weight each third sequence by its coverage of the residue pair: a
    /// sequence in which neither residue has a partner does not vote at all,
    /// instead of voting zero. Without this, posteriors shrink with every
    /// sequence that lacks the region.
    pub abstain: bool,
    /// Share of its weight with which a third sequence votes even when
    /// neither residue has a partner in it (only with `abstain`). At 0 such
    /// a sequence does not vote; at 1 it votes zero with full weight, as in
    /// the plain transformation. Values in between favour regions that most
    /// sequences share over regions that only two sequences share.
    pub absent_vote: f32,
    /// At most this many entries are kept per row.
    pub row_cap: usize,
    /// At most this many third sequences are used per pair (0 = all): those
    /// with the largest weight times similarity to both sequences of the pair.
    pub witness_cap: usize,
}

/// One round of the transformation with per-sequence weights.
pub fn relax(table: &PairTable, weights: &[f32], settings: Relax, lens: &[usize]) -> PairTable {
    let n = table.n;
    let pairs = pair_list(n);
    let aligned = if settings.abstain {
        aligned_probabilities(table, lens)
    } else {
        Vec::new()
    };
    let similarity = similarities(table, lens);
    let upper: Vec<SparseMat> = pairs
        .par_iter()
        .map_init(Scratch::default, |scratch, &(x, y)| {
            relax_pair(
                table,
                weights,
                settings,
                &aligned,
                &similarity,
                x,
                y,
                lens,
                scratch,
            )
        })
        .collect();
    PairTable::from_upper(n, upper)
}

/// Expected aligned fraction of every ordered pair, row-major `n x n`.
fn similarities(table: &PairTable, lens: &[usize]) -> Vec<f32> {
    let n = table.n;
    let mut out = vec![0.0f32; n * n];
    for x in 0..n {
        for y in 0..n {
            if x != y {
                out[x * n + y] = table.get(x, y).mass() / lens[x].min(lens[y]) as f32;
            }
        }
    }
    out
}

/// For each sequence `x`, a row-major `len_x x n` matrix: the probability that
/// residue `i` of `x` has a partner in sequence `z` (zero for `z = x`).
fn aligned_probabilities(table: &PairTable, lens: &[usize]) -> Vec<Vec<f32>> {
    let n = table.n;
    (0..n)
        .into_par_iter()
        .map(|x| {
            let mut out = vec![0.0f32; lens[x] * n];
            for z in (0..n).filter(|&z| z != x) {
                let mat = table.get(x, z);
                for i in 0..lens[x] {
                    out[i * n + z] = mat.row(i).1.iter().sum::<f32>().min(1.0);
                }
            }
            out
        })
        .collect()
}

/// Per-thread buffers of `relax_pair`.
#[derive(Default)]
struct Scratch {
    acc: Vec<f32>,
    span: Vec<(u32, u32)>,
    witness: Vec<f32>,
}

/// Pairs with more cells than this use one accumulator row at a time instead
/// of a dense `len_x x len_y` accumulator.
const DENSE_CELLS: usize = 1 << 24;

#[allow(clippy::too_many_arguments)]
fn relax_pair(
    table: &PairTable,
    weights: &[f32],
    settings: Relax,
    aligned: &[Vec<f32>],
    similarity: &[f32],
    x: usize,
    y: usize,
    lens: &[usize],
    scratch: &mut Scratch,
) -> SparseMat {
    let n = table.n;
    let (len_x, len_y) = (lens[x], lens[y]);
    let Scratch { acc, span, witness } = scratch;
    // Weights of the third sequences; x and y themselves are not witnesses.
    witness.clear();
    witness.extend_from_slice(weights);
    witness[x] = 0.0;
    witness[y] = 0.0;
    if settings.witness_cap > 0 && n > settings.witness_cap + 2 {
        // Keep the third sequences that are most informative for this pair.
        let mut ranked: Vec<(f32, usize)> = (0..n)
            .filter(|&z| z != x && z != y)
            .map(|z| {
                (
                    weights[z] * similarity[x * n + z] * similarity[z * n + y],
                    z,
                )
            })
            .collect();
        ranked.select_nth_unstable_by(settings.witness_cap, |a, b| b.0.total_cmp(&a.0));
        for &(_, z) in &ranked[settings.witness_cap..] {
            witness[z] = 0.0;
        }
    }
    let direct_weight = settings.direct * 0.5 * (weights[x] + weights[y]);
    let full_weight = direct_weight + witness.iter().sum::<f32>();
    let direct = table.get(x, y);

    // Rows of the accumulator handled per pass: all of them when the dense
    // matrix is small enough, else one row at a time.
    let block = if len_x * len_y <= DENSE_CELLS {
        len_x
    } else {
        1
    };
    if acc.len() < block * len_y {
        acc.resize(block * len_y, 0.0);
    }
    let mut out = SparseMat::with_rows(len_x, len_y);
    let mut first = 0;
    while first < len_x {
        let rows = block.min(len_x - first);
        span.clear();
        span.resize(rows, (u32::MAX, 0));
        // Third sequences in the outer loop: each pass streams through one
        // matrix x-z and reads rows of one matrix z-y in nearly increasing
        // order, which keeps the memory access local.
        for (z, &wz) in witness.iter().enumerate() {
            if wz == 0.0 {
                continue;
            }
            let xz = table.get(x, z);
            let zy = table.get(z, y);
            for r in 0..rows {
                let (ks, p1s) = xz.row(first + r);
                if ks.is_empty() {
                    continue;
                }
                let row = &mut acc[r * len_y..(r + 1) * len_y];
                let (mut lo, mut hi) = span[r];
                for (&k, &p1) in ks.iter().zip(p1s) {
                    if p1 < settings.factor_cutoff {
                        continue;
                    }
                    let scaled = wz * p1;
                    let (js, p2s) = zy.row(k as usize);
                    for (&j, &p2) in js.iter().zip(p2s) {
                        row[j as usize] += scaled * p2;
                    }
                    if let (Some(&a), Some(&b)) = (js.first(), js.last()) {
                        lo = lo.min(a);
                        hi = hi.max(b);
                    }
                }
                span[r] = (lo, hi);
            }
        }
        for r in 0..rows {
            let i = first + r;
            let row = &mut acc[r * len_y..(r + 1) * len_y];
            let (mut lo, mut hi) = span[r];
            let (cols, vals) = direct.row(i);
            for (&j, &p) in cols.iter().zip(vals) {
                row[j as usize] += direct_weight * p;
                lo = lo.min(j);
                hi = hi.max(j);
            }
            if lo <= hi {
                let cover_x = if settings.abstain {
                    &aligned[x][i * n..(i + 1) * n]
                } else {
                    &[][..]
                };
                // Smallest possible denominator of this row: every third
                // sequence votes at least with its coverage of residue i.
                let witness_weight = full_weight - direct_weight;
                let present = 1.0 - settings.absent_vote;
                let floor = if settings.abstain {
                    direct_weight
                        + settings.absent_vote * witness_weight
                        + present * kernels::dot(witness, cover_x)
                } else {
                    full_weight
                };
                for j in lo..=hi {
                    let total = row[j as usize];
                    if total == 0.0 {
                        continue;
                    }
                    row[j as usize] = 0.0;
                    if total < settings.cutoff * floor {
                        continue;
                    }
                    let denominator = if settings.abstain {
                        let cover_y = &aligned[y][j as usize * n..(j as usize + 1) * n];
                        direct_weight
                            + settings.absent_vote * witness_weight
                            + present * kernels::weighted_max_sum(witness, cover_x, cover_y)
                    } else {
                        full_weight
                    };
                    let value = total / denominator;
                    if denominator > 0.0 && value >= settings.cutoff {
                        out.push(j, value.min(1.0));
                    }
                }
            }
            out.cap_open_row(settings.row_cap);
            out.finish_row();
        }
        first += rows;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Three sequences of three residues, all aligned position by position
    /// with probability 0.5: consistency must keep the diagonal and raise it
    /// no higher than 1.
    #[test]
    fn relax_reinforces_a_consistent_diagonal() {
        let diagonal = || {
            let mut m = SparseMat::with_rows(3, 3);
            for i in 0..3 {
                m.push(i, 0.5);
                m.finish_row();
            }
            m
        };
        let table = PairTable::from_upper(3, vec![diagonal(), diagonal(), diagonal()]);
        for abstain in [false, true] {
            let settings = Relax {
                direct: 2.0,
                factor_cutoff: 0.0,
                cutoff: 0.01,
                abstain,
                absent_vote: 0.0,
                row_cap: 10,
                witness_cap: 0,
            };
            let relaxed = relax(&table, &[1.0, 1.0, 1.0], settings, &[3, 3, 3]);
            for (x, y) in [(0, 1), (0, 2), (1, 2), (2, 0)] {
                let mat = relaxed.get(x, y);
                for i in 0..3 {
                    let (cols, vals) = mat.row(i);
                    assert_eq!(cols, &[i as u32]);
                    // Plain: (2 * 0.5 + 0.25) / 3. Coverage-weighted: (1 + 0.25) / (2 + 0.5).
                    let expected = if abstain { 0.5 } else { 1.25 / 3.0 };
                    assert!(
                        (vals[0] - expected).abs() < 1e-6,
                        "{abstain} {x} {y}: {}",
                        vals[0]
                    );
                }
            }
        }
    }
}
