//! Consistency transformation of pairwise posteriors.
//!
//! Each pair matrix is replaced by a weighted mean of itself and of the
//! products through every third sequence: evidence that `x_i ~ z_k` and
//! `z_k ~ y_j` supports `x_i ~ y_j`.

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
    /// At most this many entries are kept per row.
    pub row_cap: usize,
}

/// One round of the transformation with per-sequence weights.
pub fn relax(table: &PairTable, weights: &[f32], settings: Relax, lens: &[usize]) -> PairTable {
    let n = table.n;
    let pairs = pair_list(n);
    let aligned = if settings.abstain { aligned_probabilities(table, lens) } else { Vec::new() };
    let upper: Vec<SparseMat> = pairs
        .par_iter()
        .map_init(Scratch::default, |scratch, &(x, y)| {
            relax_pair(table, weights, settings, &aligned, x, y, lens, scratch)
        })
        .collect();
    PairTable::from_upper(n, upper)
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
    touched: Vec<u32>,
    witness: Vec<f32>,
}

#[allow(clippy::too_many_arguments)]
fn relax_pair(
    table: &PairTable,
    weights: &[f32],
    settings: Relax,
    aligned: &[Vec<f32>],
    x: usize,
    y: usize,
    lens: &[usize],
    scratch: &mut Scratch,
) -> SparseMat {
    let n = table.n;
    let (len_x, len_y) = (lens[x], lens[y]);
    let Scratch { acc, touched, witness } = scratch;
    acc.clear();
    acc.resize(len_y, 0.0);
    // Weights of the third sequences; x and y themselves are not witnesses.
    witness.clear();
    witness.extend_from_slice(weights);
    witness[x] = 0.0;
    witness[y] = 0.0;
    let direct_weight = settings.direct * 0.5 * (weights[x] + weights[y]);
    let full_weight = direct_weight + witness.iter().sum::<f32>();
    let direct = table.get(x, y);
    let mut out = SparseMat::with_rows(len_x, len_y);
    for i in 0..len_x {
        touched.clear();
        let (cols, vals) = direct.row(i);
        for (&j, &p) in cols.iter().zip(vals) {
            acc[j as usize] = direct_weight * p;
            touched.push(j);
        }
        for z in 0..n {
            let wz = witness[z];
            if wz == 0.0 {
                continue;
            }
            let xz = table.get(x, z);
            let zy = table.get(z, y);
            let (ks, p1s) = xz.row(i);
            for (&k, &p1) in ks.iter().zip(p1s) {
                if p1 < settings.factor_cutoff {
                    continue;
                }
                let scaled = wz * p1;
                let (js, p2s) = zy.row(k as usize);
                for (&j, &p2) in js.iter().zip(p2s) {
                    if p2 < settings.factor_cutoff {
                        continue;
                    }
                    let slot = &mut acc[j as usize];
                    if *slot == 0.0 {
                        touched.push(j);
                    }
                    *slot += scaled * p2;
                }
            }
        }
        touched.sort_unstable();
        touched.dedup();
        let cover_x = if settings.abstain { &aligned[x][i * n..(i + 1) * n] } else { &[][..] };
        for &j in touched.iter() {
            let total = acc[j as usize];
            acc[j as usize] = 0.0;
            // The denominator is at least the direct weight, so this bound is safe.
            if total < settings.cutoff * direct_weight {
                continue;
            }
            let denominator = if settings.abstain {
                let cover_y = &aligned[y][j as usize * n..(j as usize + 1) * n];
                let mut voting = 0.0f32;
                for ((&w, &a), &b) in witness.iter().zip(cover_x).zip(cover_y) {
                    voting += w * a.max(b);
                }
                direct_weight + voting
            } else {
                full_weight
            };
            let value = total / denominator;
            if value >= settings.cutoff {
                out.push(j, value.min(1.0));
            }
        }
        out.cap_open_row(settings.row_cap);
        out.finish_row();
    }
    out
}
