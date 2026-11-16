//! Posterior match probabilities of a sequence pair under a local pair model.
//!
//! The model has one match state and two pairs of gap states (short and long
//! gaps, as in ProbCons). An alignment is a core that starts and ends with a
//! match; residues before and after the core are unaligned flanks. A flank of
//! `k` residues has weight `t_open * t_ext^(k-1)`, so `t_ext = 1` gives a fully
//! local model and smaller values pull towards a global one. Emissions are
//! odds ratios, supplied by the caller as a dense `n x m` matrix.
//!
//! Forward and backward run in probability space with one scale factor per
//! row, so the inner loops are plain multiply-adds that the compiler
//! vectorises; only the horizontal gap recurrence is serial.

use crate::kernels;
use crate::sparse::SparseMat;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// Nanoseconds spent in the forward pass, the backward pass and the posterior
/// extraction, summed over all threads (for `verbose` reports).
pub static STAGE_NANOS: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];

/// Transition weights of the pair model.
#[derive(Clone, Copy, Debug)]
pub struct PairModel {
    /// Weight of opening a short gap from a match.
    pub d1: f32,
    /// Weight of extending a short gap.
    pub e1: f32,
    /// Weight of opening a long gap from a match.
    pub d2: f32,
    /// Weight of extending a long gap.
    pub e2: f32,
    /// Weight of the first residue of an unaligned flank.
    pub t_open: f32,
    /// Weight of each further residue of a short flank.
    pub t_ext: f32,
    /// Share of flanks that are long (a terminal extension or a missing domain).
    pub t_long: f32,
    /// Weight of each further residue of a long flank.
    pub t_long_ext: f32,
}

impl PairModel {
    fn a_mm(&self) -> f32 {
        1.0 - 2.0 * self.d1 - 2.0 * self.d2
    }
    fn a_1m(&self) -> f32 {
        1.0 - self.e1
    }
    fn a_2m(&self) -> f32 {
        1.0 - self.e2
    }

    /// Weight of an unaligned flank of each length `0..=len`: a mixture of a
    /// short kind, costly per residue, and a long kind, nearly free per
    /// residue but rare. Short overhangs are thus pushed into the alignment,
    /// while a terminal extension or a missing domain pays once.
    fn flank_weights(&self, len: usize) -> Vec<f32> {
        let mut weights = Vec::with_capacity(len + 1);
        weights.push(1.0f32);
        let mut short = self.t_open as f64 * (1.0 - self.t_long as f64);
        let mut long = self.t_open as f64 * self.t_long as f64;
        for _ in 0..len {
            weights.push((short + long).max(FLANK_FLOOR) as f32);
            short *= self.t_ext as f64;
            long *= self.t_long_ext as f64;
        }
        weights
    }
}

/// Reusable buffers for one thread.
#[derive(Default)]
pub struct Workspace {
    /// Scratch for callers that build emission rows from a per-class profile.
    pub profile: Vec<f32>,
    emis: Vec<f32>,
    /// Forward values of the match state, `(n + 1) x (m + 1)`.
    fmat: Vec<f32>,
    /// Forward values of the two vertical gap states at every `GAP_BLOCK`-th
    /// row, and of the rows of the block that the backward pass is in.
    gap_checkpoints: [Vec<f32>; 2],
    gap_block: [Vec<f32>; 2],
    /// Scale factor of each row of the forward pass.
    scales: Vec<f32>,
    rows: [Vec<f32>; 14],
    log_s: Vec<f64>,
    /// Per row: log weight of the alignments whose core ends in that row, and
    /// the posterior probability that the core ends in an earlier row.
    end_terms: Vec<f64>,
    ends_before: Vec<f64>,
    tmp_col: Vec<u32>,
    tmp_val: Vec<f32>,
    row_start: Vec<u32>,
}

impl Workspace {
    /// The `n x m` emission-odds buffer, row-major, to be filled before `posterior`.
    pub fn emissions_mut(&mut self, n: usize, m: usize) -> &mut [f32] {
        self.emis.resize(n * m, 0.0);
        &mut self.emis[..n * m]
    }
}

/// Flank weights never fall below this value, so a start far from the sequence
/// end keeps a non-zero weight in single precision.
const FLANK_FLOOR: f64 = 1e-24;

/// Emission odds that `posterior` handles. The first row of the forward pass
/// is not scaled yet: there a start weight is a flank weight, at least
/// `FLANK_FLOOR`, times an emission. With emissions in this range the product
/// stays above the smallest single-precision number, so no alignment is lost
/// before the row test can see it. `pipeline::align` keeps its emissions in
/// the range through the limits on `temp`, `sub_mix` and the match logits.
pub const EMISSION_RANGE: (f32, f32) = (1e-12, 1e16);

/// Smallest row sum treated as non-zero when rescaling.
const TINY: f32 = 1e-30;

/// Compute the posterior match matrix of a pair whose emission odds are in the
/// workspace. Entries below `cutoff` are dropped and at most `row_cap` entries
/// are kept per row. Returns the matrix and the natural log of the partition
/// function.
pub fn posterior(
    ws: &mut Workspace,
    n: usize,
    m: usize,
    model: &PairModel,
    cutoff: f32,
    row_cap: usize,
) -> (SparseMat, f64) {
    debug_assert!(
        ws.emis[..n * m]
            .iter()
            .all(|e| (EMISSION_RANGE.0..=EMISSION_RANGE.1).contains(e)),
        "emission odds outside the supported range"
    );
    let (sparse, check) = posterior_scaled(ws, n, m, model, cutoff, row_cap, GAP_TERM_BELOW);
    if check.is_consistent() {
        return (sparse, check.log_z_forward);
    }
    // Double precision widens the range inside a row from 38 to 308 orders of
    // magnitude, which is enough for most pairs that fail in single precision.
    FALLBACKS.fetch_add(1, Ordering::Relaxed);
    let (sparse, check) = posterior_scaled_f64(&ws.emis, n, m, model, cutoff, row_cap);
    if check.is_consistent() {
        return (sparse, check.log_z_forward);
    }
    LOG_SPACE_FALLBACKS.fetch_add(1, Ordering::Relaxed);
    posterior_log_space(&ws.emis, n, m, model, cutoff, row_cap)
}

/// Number of pairs recomputed in double precision, and of those, the number
/// that needed the log-space recursion (for `verbose` reports).
pub static FALLBACKS: AtomicU64 = AtomicU64::new(0);
pub static LOG_SPACE_FALLBACKS: AtomicU64 = AtomicU64::new(0);

/// Largest accepted difference between the forward and backward log
/// partition functions, and largest accepted deviation of a row's total
/// posterior mass from one.
const LOG_Z_TOLERANCE: f64 = 0.02;
const ROW_TOLERANCE: f64 = 0.02;
/// A row whose match and flank terms reach this total needs no gap term: at
/// most a quarter of the tolerance can be missing from it.
const GAP_TERM_BELOW: f64 = 1.0 - ROW_TOLERANCE / 4.0;

/// Identities that the scaled recursion must satisfy.
///
/// One scale per row keeps about 38 orders of magnitude inside a row in single
/// precision. That is not enough when two alignments that cannot lie on one
/// path are both likely (swapped domains, some repeat arrangements): where
/// one of them outweighs the other by more than the range, the forward pass
/// drops the weaker one, and the backward pass can drop the other.
///
/// Two tests detect every such loss of more than about 2% of the probability.
/// The partition function of the forward pass equals that of the backward
/// pass. And every residue of the first sequence is in exactly one of four
/// places: matched, in a gap, before the core or after it. The posterior
/// probabilities of these, each a product of a forward and a backward value,
/// therefore sum to one in every row; a row where the two passes kept
/// different alignments sums to less.
struct Check {
    log_z_forward: f64,
    log_z_backward: f64,
    /// Largest deviation of a row's total posterior mass from one.
    worst_row: f64,
}

impl Check {
    fn is_consistent(&self) -> bool {
        (self.log_z_forward - self.log_z_backward).abs() < LOG_Z_TOLERANCE
            && self.worst_row < ROW_TOLERANCE
    }
}

/// Number of rows between stored forward values of the vertical gap states.
/// The backward pass recomputes the rows in between, one block at a time, so
/// that the row test reads them from the cache and not from a full matrix.
const GAP_BLOCK: usize = 8;

/// Recompute the forward values of one vertical gap state for the rows
/// `after + 1 ..= last`, from the stored row `after` (`checkpoint`), with the
/// operations of the forward pass. Row `r` goes to slot `r - after` of `block`.
fn rebuild_gap_rows(
    block: &mut [f32],
    checkpoint: &[f32],
    (fmat, scales, after, last): (&[f32], &[f32], usize, usize),
    open: f32,
    extend: f32,
) {
    let width = checkpoint.len();
    block[..width].copy_from_slice(checkpoint);
    for row in after + 1..=last {
        let inv = 1.0 / scales[row - 1];
        let (previous, current) = block.split_at_mut((row - after) * width);
        let previous = &previous[(row - after - 1) * width..];
        let matches = &fmat[(row - 1) * width..row * width];
        kernels::lin2(
            &mut current[1..width],
            open * inv,
            &matches[1..],
            extend * inv,
            &previous[1..width],
        );
    }
}

/// Fold the total posterior mass of one row into the largest deviation so far.
fn worst_deviation(worst: f64, row_mass: f64) -> f64 {
    let deviation = (row_mass - 1.0).abs();
    if deviation.is_nan() {
        f64::INFINITY
    } else {
        worst.max(deviation)
    }
}

/// Posterior probability, for each row, that the core ends in an earlier row.
fn ends_before(end_terms: &[f64], log_z: f64, out: &mut Vec<f64>) {
    out.clear();
    out.push(0.0);
    let mut total = 0.0f64;
    for term in end_terms {
        out.push(total);
        total += (term - log_z).exp();
    }
}

/// The scaled, vectorised forward-backward recursion. The row test adds the
/// gap term only in rows whose other terms sum to less than `gap_term_below`.
fn posterior_scaled(
    ws: &mut Workspace,
    n: usize,
    m: usize,
    model: &PairModel,
    cutoff: f32,
    row_cap: usize,
    gap_term_below: f64,
) -> (SparseMat, Check) {
    assert!(n > 0 && m > 0, "empty sequence");
    assert_eq!(ws.emis.len(), n * m, "emissions not filled for this pair");
    let width = m + 2;
    for row in ws.rows.iter_mut() {
        row.clear();
        row.resize(width, 0.0);
    }
    // Only row 0 and column 0 must be zero; every other cell is written
    // before it is read, so stale values from earlier pairs are harmless.
    if ws.fmat.len() < (n + 1) * (m + 1) {
        ws.fmat.resize((n + 1) * (m + 1), 0.0);
    }
    ws.fmat[..m + 1].iter_mut().for_each(|v| *v = 0.0);
    for i in 1..=n {
        ws.fmat[i * (m + 1)] = 0.0;
    }
    // The gap rows follow the same rule: only the stored row 0 must be zero.
    for (checkpoints, block) in ws.gap_checkpoints.iter_mut().zip(&mut ws.gap_block) {
        if checkpoints.len() < (n / GAP_BLOCK + 1) * (m + 1) {
            checkpoints.resize((n / GAP_BLOCK + 1) * (m + 1), 0.0);
        }
        checkpoints[..m + 1].iter_mut().for_each(|v| *v = 0.0);
        if block.len() < (GAP_BLOCK + 1) * (m + 1) {
            block.resize((GAP_BLOCK + 1) * (m + 1), 0.0);
        }
    }
    ws.scales.clear();
    ws.scales.resize(n + 1, 1.0);
    ws.log_s.clear();
    ws.log_s.resize(n + 2, 0.0);
    ws.end_terms.clear();
    ws.end_terms.resize(n, f64::NEG_INFINITY);

    let tw_x = model.flank_weights(n);
    let tw_y = model.flank_weights(m);
    // start_y[j] = weight of leaving j-1 residues of y unaligned before a match at j;
    // end_y[j] = weight of leaving m-j residues unaligned after a match at j.
    let mut start_y = vec![0.0f32; width];
    let mut end_y = vec![0.0f32; width];
    for j in 1..=m {
        start_y[j] = tw_y[j - 1];
        end_y[j] = tw_y[m - j];
    }
    let (a_mm, a_1m, a_2m) = (model.a_mm(), model.a_1m(), model.a_2m());
    let (d1, e1, d2, e2) = (model.d1, model.e1, model.d2, model.e2);

    let [g1p, g2p, x1p, x2p, g1c, g2c, x1c, x2c, we, base, bx1, bx2, y1, y2] = &mut ws.rows;

    // ---- forward ----
    // Cell j of a row lives at index j (1..=m); index 0 is the zero boundary.
    let clock = Instant::now();
    let mut inv = 1.0f32;
    for i in 1..=n {
        let start_i = (tw_x[i - 1] as f64 * (-ws.log_s[i]).exp()) as f32;
        let (head, tail) = ws.fmat.split_at_mut(i * (m + 1));
        let pm = &head[(i - 1) * (m + 1)..];
        let cm = &mut tail[..m + 1];
        let em = &ws.emis[(i - 1) * m..i * m];
        // M(i,j) = e(i,j) * [a_mm M + a_1m G1 + a_2m G2 at (i-1,j-1) + start],
        // with the previous row divided by its scale factor.
        kernels::lin4_mul(
            &mut cm[1..m + 1],
            em,
            a_mm * inv,
            &pm[..m],
            a_1m * inv,
            &g1p[..m],
            a_2m * inv,
            &g2p[..m],
            start_i,
            &start_y[1..m + 1],
        );
        // Vertical gaps: X(i,j) = d M(i-1,j) + e X(i-1,j).
        kernels::lin2(
            &mut x1c[1..m + 1],
            d1 * inv,
            &pm[1..m + 1],
            e1 * inv,
            &x1p[1..m + 1],
        );
        kernels::lin2(
            &mut x2c[1..m + 1],
            d2 * inv,
            &pm[1..m + 1],
            e2 * inv,
            &x2p[1..m + 1],
        );
        // Horizontal gaps: Y(i,j) = d M(i,j-1) + e Y(i,j-1).
        kernels::scan_forward(&cm[..m], d1, e1, &mut y1[1..m + 1]);
        kernels::scan_forward(&cm[..m], d2, e2, &mut y2[1..m + 1]);
        kernels::lin2(&mut g1c[1..m + 1], 1.0, &x1c[1..m + 1], 1.0, &y1[1..m + 1]);
        kernels::lin2(&mut g2c[1..m + 1], 1.0, &x2c[1..m + 1], 1.0, &y2[1..m + 1]);

        let z_row = kernels::dot(&cm[1..m + 1], &end_y[1..m + 1]);
        if z_row > 0.0 {
            ws.end_terms[i - 1] = (z_row as f64 * tw_x[n - i] as f64).ln() + ws.log_s[i];
        }
        let mut c = kernels::sum3(&cm[1..m + 1], &x1c[1..m + 1], &x2c[1..m + 1]);
        if c.is_nan() || c <= TINY {
            c = 1.0;
        }
        ws.log_s[i + 1] = ws.log_s[i] + (c as f64).ln();
        ws.scales[i] = c;
        inv = 1.0 / c;
        if i % GAP_BLOCK == 0 {
            let slot = i / GAP_BLOCK * (m + 1);
            ws.gap_checkpoints[0][slot + 1..slot + m + 1].copy_from_slice(&x1c[1..m + 1]);
            ws.gap_checkpoints[1][slot + 1..slot + m + 1].copy_from_slice(&x2c[1..m + 1]);
        }
        std::mem::swap(g1p, g1c);
        std::mem::swap(g2p, g2c);
        std::mem::swap(x1p, x1c);
        std::mem::swap(x2p, x2c);
    }
    let log_z = log_sum_exp(&ws.end_terms);
    ends_before(&ws.end_terms, log_z, &mut ws.ends_before);
    STAGE_NANOS[0].fetch_add(clock.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let clock = Instant::now();
    let mut extract_nanos = 0u64;

    // ---- backward, emitting posterior rows from the last to the first ----
    // Reuse the forward row buffers: bm/nm live in g1c/g1p, next-row gaps in x1p/x2p.
    let (bm, nm, nx1, nx2) = (g1c, g1p, x1p, x2p);
    for buffer in [
        &mut *bm, &mut *nm, &mut *nx1, &mut *nx2, &mut *we, &mut *y1, &mut *y2,
    ] {
        buffer.iter_mut().for_each(|v| *v = 0.0);
    }
    ws.tmp_col.clear();
    ws.tmp_val.clear();
    ws.row_start.clear();
    ws.row_start.resize(n + 2, 0);
    let mut log_r = 0.0f64;
    let mut z_backward_terms: Vec<f64> = Vec::with_capacity(n);
    // Posterior probability that the core starts in a later row, and the
    // largest deviation of a row's total posterior mass from one.
    let mut starts_after = 0.0f64;
    let mut worst_row = 0.0f64;
    // First row of the block whose gap rows are in `ws.gap_block`.
    let mut built_block = usize::MAX;
    inv = 1.0;
    for i in (1..=n).rev() {
        // we[j] = e(i+1,j) * B_M(i+1,j) / scale: the diagonal continuation.
        if i < n {
            kernels::mul_scaled(
                &mut we[1..m + 1],
                &ws.emis[i * m..(i + 1) * m],
                &nm[1..m + 1],
                inv,
            );
        }
        let end_i = (tw_x[n - i] as f64 * (-log_r).exp()) as f32;
        // B_X(i,j) = a we[j+1] + e B_X(i+1,j).
        kernels::lin2(
            &mut bx1[1..m + 1],
            a_1m,
            &we[2..m + 2],
            e1 * inv,
            &nx1[1..m + 1],
        );
        kernels::lin2(
            &mut bx2[1..m + 1],
            a_2m,
            &we[2..m + 2],
            e2 * inv,
            &nx2[1..m + 1],
        );
        // Part of B_M(i,j) that does not involve this row's horizontal gaps.
        kernels::lin4(
            &mut base[1..m + 1],
            end_i,
            &end_y[1..m + 1],
            a_mm,
            &we[2..m + 2],
            d1 * inv,
            &nx1[1..m + 1],
            d2 * inv,
            &nx2[1..m + 1],
        );
        // B_Y(i,j) = a we[j+1] + e B_Y(i,j+1), right to left.
        kernels::scan_backward(&we[2..m + 2], a_1m, e1, &mut y1[1..m + 1]);
        kernels::scan_backward(&we[2..m + 2], a_2m, e2, &mut y2[1..m + 1]);
        y1[m + 1] = 0.0;
        y2[m + 1] = 0.0;
        // B_M(i,j) = base + d1 B_Y1(i,j+1) + d2 B_Y2(i,j+1).
        kernels::lin2_add(
            &mut bm[1..m + 1],
            d1,
            &y1[2..m + 2],
            d2,
            &y2[2..m + 2],
            &base[1..m + 1],
        );

        // Posterior of row i: a single-precision screen over blocks of cells,
        // slightly loose, then the exact test inside blocks that pass.
        let extract_clock = Instant::now();
        let k = (ws.log_s[i] + log_r - log_z).exp();
        let fm = &ws.fmat[i * (m + 1) + 1..(i + 1) * (m + 1)];
        // Terms of the consistency identities (see `Check`): residue i is
        // matched, in a gap, before the core or after it.
        let matched = kernels::dot(fm, &bm[1..m + 1]) as f64;
        let mut row_mass = matched * k + starts_after + ws.ends_before[i];
        // The gap term needs the forward gap rows of this block, which are
        // recomputed, so it is added only where the other terms leave room.
        if row_mass.is_nan() || row_mass < gap_term_below {
            let block_start = (i - 1) / GAP_BLOCK * GAP_BLOCK;
            if built_block != block_start {
                let last = (block_start + GAP_BLOCK).min(n);
                let gaps = [(d1, e1), (d2, e2)];
                for (g, &(open, extend)) in gaps.iter().enumerate() {
                    let checkpoint = &ws.gap_checkpoints[g][block_start / GAP_BLOCK * (m + 1)..];
                    let rows = (&ws.fmat[..], &ws.scales[..], block_start, last);
                    rebuild_gap_rows(
                        &mut ws.gap_block[g],
                        &checkpoint[..m + 1],
                        rows,
                        open,
                        extend,
                    );
                }
                built_block = block_start;
            }
            let slot = (i - block_start) * (m + 1) + 1..(i - block_start + 1) * (m + 1);
            let in_gap = kernels::dot(&ws.gap_block[0][slot.clone()], &bx1[1..m + 1]) as f64
                + kernels::dot(&ws.gap_block[1][slot], &bx2[1..m + 1]) as f64;
            row_mass += in_gap * k;
        }
        worst_row = worst_deviation(worst_row, row_mass);
        let started = kernels::dot3(
            &start_y[1..m + 1],
            &ws.emis[(i - 1) * m..i * m],
            &bm[1..m + 1],
        );
        if started > 0.0 {
            let term = (started as f64 * tw_x[i - 1] as f64).ln() + log_r;
            z_backward_terms.push(term);
            starts_after += (term - log_z).exp();
        }
        ws.row_start[i] = ws.tmp_col.len() as u32;
        let threshold = cutoff as f64 / k;
        let screen = (threshold * 0.999).clamp(0.0, f32::MAX as f64) as f32;
        let bm_row = &bm[1..m + 1];
        let (tmp_col, tmp_val) = (&mut ws.tmp_col, &mut ws.tmp_val);
        kernels::for_blocks_above(fm, bm_row, screen, |start, end| {
            for j in start..end {
                let raw = fm[j] as f64 * bm_row[j] as f64;
                if raw >= threshold && raw > 0.0 {
                    tmp_col.push(j as u32);
                    tmp_val.push((raw * k).min(1.0) as f32);
                }
            }
        });
        extract_nanos += extract_clock.elapsed().as_nanos() as u64;

        let mut r = kernels::sum3(&bm[1..m + 1], &bx1[1..m + 1], &bx2[1..m + 1]);
        if r.is_nan() || r <= TINY {
            r = 1.0;
        }
        log_r += (r as f64).ln();
        inv = 1.0 / r;
        std::mem::swap(bm, nm);
        std::mem::swap(bx1, nx1);
        std::mem::swap(bx2, nx2);
    }
    ws.row_start[n + 1] = 0;
    let backward_nanos = (clock.elapsed().as_nanos() as u64).saturating_sub(extract_nanos);
    STAGE_NANOS[1].fetch_add(backward_nanos, Ordering::Relaxed);
    STAGE_NANOS[2].fetch_add(extract_nanos, Ordering::Relaxed);

    // Rows were produced last to first; copy them into row order.
    let mut out = SparseMat::with_rows(n, m);
    out.col.reserve(ws.tmp_col.len());
    out.val.reserve(ws.tmp_val.len());
    for i in 1..=n {
        // Row i was written after row i + 1, so it ends where row i - 1 starts.
        let start = ws.row_start[i] as usize;
        let end = if i == 1 {
            ws.tmp_col.len()
        } else {
            ws.row_start[i - 1] as usize
        };
        out.col.extend_from_slice(&ws.tmp_col[start..end]);
        out.val.extend_from_slice(&ws.tmp_val[start..end]);
        out.cap_open_row(row_cap);
        out.finish_row();
    }
    let check = Check {
        log_z_forward: log_z,
        log_z_backward: log_sum_exp(&z_backward_terms),
        worst_row,
    };
    (out, check)
}

/// The scaled recursion of `posterior_scaled` in double precision, written as
/// plain loops. About five times slower than the vector version.
fn posterior_scaled_f64(
    emis: &[f32],
    n: usize,
    m: usize,
    model: &PairModel,
    cutoff: f32,
    row_cap: usize,
) -> (SparseMat, Check) {
    let width = m + 2;
    let tw_x: Vec<f64> = model.flank_weights(n).iter().map(|&w| w as f64).collect();
    let tw_y: Vec<f64> = model.flank_weights(m).iter().map(|&w| w as f64).collect();
    let (a_mm, a_1m, a_2m) = (
        model.a_mm() as f64,
        model.a_1m() as f64,
        model.a_2m() as f64,
    );
    let (d1, e1, d2, e2) = (
        model.d1 as f64,
        model.e1 as f64,
        model.d2 as f64,
        model.e2 as f64,
    );
    let e = |i: usize, j: usize| emis[(i - 1) * m + (j - 1)] as f64;
    const SMALL: f64 = 1e-280;

    // Forward: fm[i][j] is the match weight divided by the scale exp(log_s[i]).
    let mut fm = vec![0.0f64; (n + 1) * width];
    // For the row test, as in `posterior_scaled`: the forward values of the
    // two vertical gap states at every `GAP_BLOCK`-th row, and all row scales.
    let mut checkpoints = [
        vec![0.0f64; (n / GAP_BLOCK + 1) * width],
        vec![0.0f64; (n / GAP_BLOCK + 1) * width],
    ];
    let mut scales = vec![1.0f64; n + 1];
    let mut log_s = vec![0.0f64; n + 2];
    let mut end_terms = vec![f64::NEG_INFINITY; n];
    let (mut g1p, mut g2p) = (vec![0.0f64; width], vec![0.0f64; width]);
    let (mut x1p, mut x2p) = (vec![0.0f64; width], vec![0.0f64; width]);
    let mut inv = 1.0f64;
    for i in 1..=n {
        let start_i = tw_x[i - 1] * (-log_s[i]).exp();
        let (mut g1c, mut g2c) = (vec![0.0f64; width], vec![0.0f64; width]);
        let (mut x1c, mut x2c) = (vec![0.0f64; width], vec![0.0f64; width]);
        let (mut y1, mut y2, mut total, mut z_row) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for j in 1..=m {
            let pm_diag = fm[(i - 1) * width + j - 1];
            let pm_up = fm[(i - 1) * width + j];
            let diag = inv * (a_mm * pm_diag + a_1m * g1p[j - 1] + a_2m * g2p[j - 1])
                + start_i * tw_y[j - 1];
            let cm = e(i, j) * diag;
            x1c[j] = inv * (d1 * pm_up + e1 * x1p[j]);
            x2c[j] = inv * (d2 * pm_up + e2 * x2p[j]);
            let left = fm[i * width + j - 1];
            y1 = d1 * left + e1 * y1;
            y2 = d2 * left + e2 * y2;
            g1c[j] = x1c[j] + y1;
            g2c[j] = x2c[j] + y2;
            fm[i * width + j] = cm;
            total += cm + x1c[j] + x2c[j];
            z_row += cm * tw_y[m - j];
        }
        if z_row > 0.0 {
            end_terms[i - 1] = (z_row * tw_x[n - i]).ln() + log_s[i];
        }
        if total.is_nan() || total <= SMALL {
            total = 1.0;
        }
        log_s[i + 1] = log_s[i] + total.ln();
        scales[i] = total;
        inv = 1.0 / total;
        if i % GAP_BLOCK == 0 {
            let slot = i / GAP_BLOCK * width;
            checkpoints[0][slot..slot + width].copy_from_slice(&x1c);
            checkpoints[1][slot..slot + width].copy_from_slice(&x2c);
        }
        (g1p, g2p, x1p, x2p) = (g1c, g2c, x1c, x2c);
    }
    let log_z = log_sum_exp(&end_terms);
    let mut before = Vec::with_capacity(n + 1);
    ends_before(&end_terms, log_z, &mut before);

    // Backward, emitting posterior rows from the last to the first.
    let mut rows: Vec<Vec<(u32, f32)>> = vec![Vec::new(); n];
    let (mut nm, mut nx1, mut nx2) = (
        vec![0.0f64; width],
        vec![0.0f64; width],
        vec![0.0f64; width],
    );
    let mut log_r = 0.0f64;
    let mut z_backward_terms: Vec<f64> = Vec::with_capacity(n);
    let mut starts_after = 0.0f64;
    let mut worst_row = 0.0f64;
    let mut block = [
        vec![0.0f64; (GAP_BLOCK + 1) * width],
        vec![0.0f64; (GAP_BLOCK + 1) * width],
    ];
    let mut built_block = usize::MAX;
    inv = 1.0;
    for i in (1..=n).rev() {
        let end_i = tw_x[n - i] * (-log_r).exp();
        let k = (log_s[i] + log_r - log_z).exp();
        let (mut bm, mut bx1, mut bx2) = (
            vec![0.0f64; width],
            vec![0.0f64; width],
            vec![0.0f64; width],
        );
        let (mut y1, mut y2, mut total, mut started) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut matched = 0.0f64;
        for j in (1..=m).rev() {
            // Diagonal continuation into the match at (i + 1, j + 1).
            let diag = if i < n && j < m {
                inv * e(i + 1, j + 1) * nm[j + 1]
            } else {
                0.0
            };
            bx1[j] = a_1m * diag + e1 * inv * nx1[j];
            bx2[j] = a_2m * diag + e2 * inv * nx2[j];
            let value = end_i * tw_y[m - j]
                + a_mm * diag
                + inv * (d1 * nx1[j] + d2 * nx2[j])
                + d1 * y1
                + d2 * y2;
            y1 = a_1m * diag + e1 * y1;
            y2 = a_2m * diag + e2 * y2;
            bm[j] = value;
            total += value + bx1[j] + bx2[j];
            started += tw_y[j - 1] * e(i, j) * value;
            let p = fm[i * width + j] * value * k;
            matched += p;
            if p >= cutoff as f64 && p > 0.0 {
                rows[i - 1].push(((j - 1) as u32, p.min(1.0) as f32));
            }
        }
        let mut row_mass = matched + starts_after + before[i];
        if row_mass.is_nan() || row_mass < GAP_TERM_BELOW {
            let block_start = (i - 1) / GAP_BLOCK * GAP_BLOCK;
            if built_block != block_start {
                let last = (block_start + GAP_BLOCK).min(n);
                let gaps = [(d1, e1), (d2, e2)];
                for (g, &(open, extend)) in gaps.iter().enumerate() {
                    let slot = block_start / GAP_BLOCK * width;
                    block[g][..width].copy_from_slice(&checkpoints[g][slot..slot + width]);
                    for row in block_start + 1..=last {
                        let (at, scale) = ((row - block_start) * width, 1.0 / scales[row - 1]);
                        for j in 1..=m {
                            let from_match = open * fm[(row - 1) * width + j];
                            block[g][at + j] =
                                scale * (from_match + extend * block[g][at - width + j]);
                        }
                    }
                }
                built_block = block_start;
            }
            let at = (i - block_start) * width;
            let in_gap: f64 = (1..=m)
                .map(|j| block[0][at + j] * bx1[j] + block[1][at + j] * bx2[j])
                .sum();
            row_mass += in_gap * k;
        }
        worst_row = worst_deviation(worst_row, row_mass);
        if started > 0.0 {
            let term = (started * tw_x[i - 1]).ln() + log_r;
            z_backward_terms.push(term);
            starts_after += (term - log_z).exp();
        }
        if total.is_nan() || total <= SMALL {
            total = 1.0;
        }
        log_r += total.ln();
        inv = 1.0 / total;
        (nm, nx1, nx2) = (bm, bx1, bx2);
    }
    let mut out = SparseMat::with_rows(n, m);
    for row in &mut rows {
        row.reverse();
        for &(col, val) in row.iter() {
            out.push(col, val);
        }
        out.cap_open_row(row_cap);
        out.finish_row();
    }
    let check = Check {
        log_z_forward: log_z,
        log_z_backward: log_sum_exp(&z_backward_terms),
        worst_row,
    };
    (out, check)
}

/// Table of `ln(1 + exp(-d))` for `d` in steps of 1/64 up to 40.
fn log1p_exp_table() -> &'static [f64] {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        (0..=40 * 64 + 1)
            .map(|k| (-(k as f64) / 64.0).exp().ln_1p())
            .collect()
    })
}

/// `ln(exp(a) + exp(b))`, by linear interpolation in the table (absolute
/// error below 1e-5).
#[inline]
fn log_add(a: f64, b: f64) -> f64 {
    let (high, low) = if a >= b { (a, b) } else { (b, a) };
    let scaled = (high - low) * 64.0;
    // The second term is negligible, absent (negative infinity), or both are absent.
    if scaled.is_nan() || scaled >= 40.0 * 64.0 {
        return high;
    }
    let table = log1p_exp_table();
    let index = scaled as usize;
    let fraction = scaled - index as f64;
    high + table[index] + fraction * (table[index + 1] - table[index])
}

/// The same posteriors by a plain log-space recursion in double precision:
/// about twenty times slower, with no limit on the dynamic range.
fn posterior_log_space(
    emis: &[f32],
    n: usize,
    m: usize,
    model: &PairModel,
    cutoff: f32,
    row_cap: usize,
) -> (SparseMat, f64) {
    let neg = f64::NEG_INFINITY;
    let ln = |v: f32| (v as f64).ln();
    let (tw_x, tw_y) = (model.flank_weights(n), model.flank_weights(m));
    let log_tw_x: Vec<f64> = tw_x.iter().map(|&w| ln(w)).collect();
    let log_tw_y: Vec<f64> = tw_y.iter().map(|&w| ln(w)).collect();
    let log_e = |i: usize, j: usize| ln(emis[(i - 1) * m + (j - 1)]);
    let a_mm = ln(model.a_mm());
    let (open, ext) = ([ln(model.d1), ln(model.d2)], [ln(model.e1), ln(model.e2)]);
    let close = [ln(model.a_1m()), ln(model.a_2m())];
    let width = m + 2;

    // Forward: the match matrix is kept, the gap states roll row by row.
    let mut fm = vec![neg; (n + 2) * width];
    let mut x_prev = [vec![neg; width], vec![neg; width]];
    let mut y_prev = [vec![neg; width], vec![neg; width]];
    let mut log_z = neg;
    for i in 1..=n {
        let mut x_cur = [vec![neg; width], vec![neg; width]];
        let mut y_cur = [vec![neg; width], vec![neg; width]];
        for j in 1..=m {
            let mut inner = log_tw_x[i - 1] + log_tw_y[j - 1];
            inner = log_add(inner, a_mm + fm[(i - 1) * width + j - 1]);
            for g in 0..2 {
                inner = log_add(inner, close[g] + x_prev[g][j - 1]);
                inner = log_add(inner, close[g] + y_prev[g][j - 1]);
            }
            let value = log_e(i, j) + inner;
            fm[i * width + j] = value;
            log_z = log_add(log_z, value + log_tw_x[n - i] + log_tw_y[m - j]);
            for g in 0..2 {
                x_cur[g][j] = log_add(open[g] + fm[(i - 1) * width + j], ext[g] + x_prev[g][j]);
                y_cur[g][j] = log_add(open[g] + fm[i * width + j - 1], ext[g] + y_cur[g][j - 1]);
            }
        }
        x_prev = x_cur;
        y_prev = y_cur;
    }

    // Backward, row by row from the end, emitting posterior rows.
    let mut rows: Vec<Vec<(u32, f32)>> = vec![Vec::new(); n];
    let mut bm_next = vec![neg; width];
    let mut bx_next = [vec![neg; width], vec![neg; width]];
    for i in (1..=n).rev() {
        let mut bm_cur = vec![neg; width];
        let mut bx_cur = [vec![neg; width], vec![neg; width]];
        let mut by = [neg, neg];
        for j in (1..=m).rev() {
            let diag = if i < n && j < m {
                log_e(i + 1, j + 1) + bm_next[j + 1]
            } else {
                neg
            };
            let mut value = log_tw_x[n - i] + log_tw_y[m - j];
            value = log_add(value, a_mm + diag);
            for g in 0..2 {
                value = log_add(value, open[g] + bx_next[g][j]);
                value = log_add(value, open[g] + by[g]);
            }
            bm_cur[j] = value;
            for g in 0..2 {
                bx_cur[g][j] = log_add(close[g] + diag, ext[g] + bx_next[g][j]);
                by[g] = log_add(close[g] + diag, ext[g] + by[g]);
            }
            let p = (fm[i * width + j] + value - log_z).exp();
            if p >= cutoff as f64 && p > 0.0 {
                rows[i - 1].push(((j - 1) as u32, p.min(1.0) as f32));
            }
        }
        bm_next = bm_cur;
        bx_next = bx_cur;
    }
    let mut out = SparseMat::with_rows(n, m);
    for row in &mut rows {
        row.reverse();
        for &(col, val) in row.iter() {
            out.push(col, val);
        }
        out.cap_open_row(row_cap);
        out.finish_row();
    }
    (out, log_z)
}

fn log_sum_exp(terms: &[f64]) -> f64 {
    let max = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if !max.is_finite() {
        return f64::NEG_INFINITY;
    }
    max + terms.iter().map(|t| (t - max).exp()).sum::<f64>().ln()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute-force enumeration of every alignment path; exact for tiny inputs.
    struct Enumerator<'a> {
        n: usize,
        m: usize,
        emis: &'a [f32],
        model: PairModel,
        tw_x: Vec<f32>,
        tw_y: Vec<f32>,
        z: f64,
        post: Vec<f64>,
        path: Vec<(usize, usize)>,
    }

    impl Enumerator<'_> {
        fn e(&self, i: usize, j: usize) -> f64 {
            self.emis[(i - 1) * self.m + (j - 1)] as f64
        }

        /// `state`: 0 match, 1/2 gap in y (consumes x), 3/4 gap in x (consumes y).
        fn walk(&mut self, state: u8, i: usize, j: usize, weight: f64) {
            let model = self.model;
            if state == 0 {
                let total = weight * self.tw_x[self.n - i] as f64 * self.tw_y[self.m - j] as f64;
                self.z += total;
                for &(a, b) in &self.path {
                    self.post[(a - 1) * self.m + (b - 1)] += total;
                }
            }
            let (to_match, ext) = match state {
                0 => (model.a_mm() as f64, 0.0),
                1 | 3 => (model.a_1m() as f64, model.e1 as f64),
                _ => (model.a_2m() as f64, model.e2 as f64),
            };
            if i < self.n && j < self.m {
                self.path.push((i + 1, j + 1));
                self.walk(0, i + 1, j + 1, weight * to_match * self.e(i + 1, j + 1));
                self.path.pop();
            }
            if i < self.n {
                match state {
                    0 => {
                        self.walk(1, i + 1, j, weight * model.d1 as f64);
                        self.walk(2, i + 1, j, weight * model.d2 as f64);
                    }
                    1 | 2 => self.walk(state, i + 1, j, weight * ext),
                    _ => {}
                }
            }
            if j < self.m {
                match state {
                    0 => {
                        self.walk(3, i, j + 1, weight * model.d1 as f64);
                        self.walk(4, i, j + 1, weight * model.d2 as f64);
                    }
                    3 | 4 => self.walk(state, i, j + 1, weight * ext),
                    _ => {}
                }
            }
        }
    }

    fn brute_force(n: usize, m: usize, emis: &[f32], model: PairModel) -> (Vec<f64>, f64) {
        let mut en = Enumerator {
            n,
            m,
            emis,
            model,
            tw_x: model.flank_weights(n),
            tw_y: model.flank_weights(m),
            z: 0.0,
            post: vec![0.0; n * m],
            path: Vec::new(),
        };
        for i in 1..=n {
            for j in 1..=m {
                let weight = en.tw_x[i - 1] as f64 * en.tw_y[j - 1] as f64 * en.e(i, j);
                en.path.push((i, j));
                en.walk(0, i, j, weight);
                en.path.pop();
            }
        }
        let z = en.z;
        (en.post.iter().map(|p| p / z).collect(), z)
    }

    /// Small deterministic generator, enough for test data.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f32 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 40) as f32) / (1u64 << 24) as f32
        }
    }

    #[test]
    fn posterior_matches_brute_force_enumeration() {
        let mut rng = Lcg(7);
        for case in 0..40 {
            let n = 1 + (case % 5);
            let m = 1 + ((case * 3) % 5);
            let model = PairModel {
                d1: 0.01 + 0.1 * rng.next(),
                e1: 0.2 + 0.5 * rng.next(),
                d2: 0.005 + 0.05 * rng.next(),
                e2: 0.6 + 0.39 * rng.next(),
                t_open: 0.1 + 0.9 * rng.next(),
                t_ext: 0.5 + 0.5 * rng.next(),
                t_long: rng.next(),
                t_long_ext: 0.9 + 0.1 * rng.next(),
            };
            let emis: Vec<f32> = (0..n * m).map(|_| 0.1 + 6.0 * rng.next()).collect();
            let (expected, z) = brute_force(n, m, &emis, model);
            let mut ws = Workspace::default();
            ws.emissions_mut(n, m).copy_from_slice(&emis);
            // The fast routine must pass its own tests here, not fall back.
            // With the gap term in every row, each row sums to one.
            let (_, check) =
                posterior_scaled(&mut ws, n, m, &model, 0.0, usize::MAX, f64::INFINITY);
            assert!(
                check.is_consistent() && check.worst_row < 1e-4,
                "case {case}: single precision flagged, row deviation {}",
                check.worst_row
            );
            let (sparse, log_z) = posterior(&mut ws, n, m, &model, 0.0, usize::MAX);
            assert!(
                (log_z - z.ln()).abs() < 1e-4,
                "case {case}: log Z {log_z} vs {}",
                z.ln()
            );
            let mut dense = vec![0.0f64; n * m];
            for i in 0..n {
                let (cols, vals) = sparse.row(i);
                for (&c, &v) in cols.iter().zip(vals) {
                    dense[i * m + c as usize] = v as f64;
                }
            }
            for (cell, (got, want)) in dense.iter().zip(&expected).enumerate() {
                assert!(
                    (got - want).abs() < 2e-4,
                    "case {case} n={n} m={m} cell {cell}: {got} vs {want}"
                );
            }
        }
    }

    /// Dense posterior matrix from the log-space routine.
    fn log_space_posterior(n: usize, m: usize, emis: &[f32], model: PairModel) -> Vec<f64> {
        dense(
            &posterior_log_space(emis, n, m, &model, 0.0, usize::MAX).0,
            n,
            m,
        )
    }

    fn dense(sparse: &SparseMat, n: usize, m: usize) -> Vec<f64> {
        let mut out = vec![0.0f64; n * m];
        for i in 0..n {
            let (cols, vals) = sparse.row(i);
            for (&c, &v) in cols.iter().zip(vals) {
                out[i * m + c as usize] = v as f64;
            }
        }
        out
    }

    #[test]
    fn log_space_routine_matches_brute_force_enumeration() {
        let mut rng = Lcg(31);
        for case in 0..20 {
            let (n, m) = (1 + case % 4, 1 + (case * 3) % 5);
            let model = PairModel {
                d1: 0.01 + 0.1 * rng.next(),
                e1: 0.2 + 0.5 * rng.next(),
                d2: 0.005 + 0.05 * rng.next(),
                e2: 0.6 + 0.39 * rng.next(),
                t_open: 0.1 + 0.9 * rng.next(),
                t_ext: 0.5 + 0.5 * rng.next(),
                t_long: rng.next(),
                t_long_ext: 0.9 + 0.1 * rng.next(),
            };
            let emis: Vec<f32> = (0..n * m).map(|_| 0.1 + 6.0 * rng.next()).collect();
            let (expected, _) = brute_force(n, m, &emis, model);
            let got = log_space_posterior(n, m, &emis, model);
            for (cell, (g, w)) in got.iter().zip(&expected).enumerate() {
                assert!((g - w).abs() < 1e-4, "case {case} cell {cell}: {g} vs {w}");
            }
        }
    }

    #[test]
    fn double_precision_routine_matches_brute_force_enumeration() {
        let mut rng = Lcg(41);
        for case in 0..20 {
            let (n, m) = (1 + case % 5, 1 + (case * 3) % 4);
            let model = PairModel {
                d1: 0.01 + 0.1 * rng.next(),
                e1: 0.2 + 0.5 * rng.next(),
                d2: 0.005 + 0.05 * rng.next(),
                e2: 0.6 + 0.39 * rng.next(),
                t_open: 0.1 + 0.9 * rng.next(),
                t_ext: 0.5 + 0.5 * rng.next(),
                t_long: rng.next(),
                t_long_ext: 0.9 + 0.1 * rng.next(),
            };
            let emis: Vec<f32> = (0..n * m).map(|_| 0.1 + 6.0 * rng.next()).collect();
            let (expected, z) = brute_force(n, m, &emis, model);
            let (sparse, check) = posterior_scaled_f64(&emis, n, m, &model, 0.0, usize::MAX);
            // A row without the gap term may lack a quarter of the tolerance;
            // a row with it sums to one.
            assert!(
                check.is_consistent() && check.worst_row <= ROW_TOLERANCE / 4.0 + 1e-9,
                "case {case}: row deviation {}",
                check.worst_row
            );
            assert!(
                (check.log_z_forward - z.ln()).abs() < 1e-9,
                "case {case}: log Z"
            );
            for (cell, (g, w)) in dense(&sparse, n, m).iter().zip(&expected).enumerate() {
                assert!((g - w).abs() < 1e-6, "case {case} cell {cell}: {g} vs {w}");
            }
        }
    }

    /// Two strong blocks that cannot be on one path: x residues 0..half match
    /// y residues half.., and x residues half.. match y residues 0..half.
    fn crossed_blocks(half: usize, first: f32, second: f32) -> Vec<f32> {
        let n = 2 * half;
        let mut emis = vec![(-2.75f32).exp(); n * n];
        for i in 0..half {
            emis[i * n + i + half] = first.exp();
            emis[(i + half) * n + i] = second.exp();
        }
        emis
    }

    #[test]
    fn non_collinear_alternatives_fall_back_to_log_space() {
        let model = PairModel {
            d1: 0.012,
            e1: 0.397,
            d2: 0.008,
            e2: 0.899,
            t_open: 0.2,
            t_ext: 0.995,
            t_long: 0.0,
            t_long_ext: 0.999,
        };
        let half = 150;
        let n = 2 * half;
        // Equal blocks share the probability; a stronger second block takes it all.
        for (first, second, want_first, want_second) in [
            (8.0f32, 8.0f32, 0.5f64, 0.5f64),
            (4.0, 8.0, 0.0, 1.0),
            (8.0, 4.0, 1.0, 0.0),
        ] {
            let emis = crossed_blocks(half, first, second);
            let mut ws = Workspace::default();
            ws.emissions_mut(n, n).copy_from_slice(&emis);
            let (sparse, log_z) = posterior(&mut ws, n, n, &model, 0.0, usize::MAX);
            assert!(log_z.is_finite());
            let got = dense(&sparse, n, n);
            let middle = half / 2;
            let p_first = got[middle * n + middle + half];
            let p_second = got[(middle + half) * n + middle];
            assert!(
                (p_first - want_first).abs() < 0.02,
                "{first} {second}: first {p_first}"
            );
            assert!(
                (p_second - want_second).abs() < 0.02,
                "{first} {second}: second {p_second}"
            );
        }
    }

    /// The crossed blocks of `crossed_blocks` between five strong diagonal
    /// cells at each end, which every likely alignment contains.
    fn anchored_crossed_blocks(block: usize) -> (usize, Vec<f32>) {
        let anchors = 5;
        let n = 2 * anchors + 2 * block;
        let strong = 8.0f32.exp();
        let mut emis = vec![(-2.75f32).exp(); n * n];
        for k in 0..anchors {
            emis[k * n + k] = strong;
            emis[(n - 1 - k) * n + (n - 1 - k)] = strong;
        }
        for k in 0..block {
            emis[(anchors + k) * n + anchors + block + k] = strong;
            emis[(anchors + block + k) * n + anchors + k] = strong;
        }
        (n, emis)
    }

    /// The forward pass loses one block and the backward pass the other. The
    /// two partition functions then agree by symmetry and the anchors keep
    /// the expected number of pairs high, so only the row test sees the loss.
    #[test]
    fn shared_anchors_do_not_hide_a_lost_alternative() {
        let model = PairModel {
            d1: 0.012,
            e1: 0.397,
            d2: 0.008,
            e2: 0.899,
            t_open: 0.2,
            t_ext: 0.995,
            t_long: 0.0,
            t_long_ext: 0.999,
        };
        // 32 rows of odds e^8 exceed the single-precision range, 120 rows
        // the double-precision range.
        for block in [32usize, 120] {
            let (n, emis) = anchored_crossed_blocks(block);
            let expected = log_space_posterior(n, n, &emis, model);
            let mut ws = Workspace::default();
            ws.emissions_mut(n, n).copy_from_slice(&emis);
            let (_, check) =
                posterior_scaled(&mut ws, n, n, &model, 0.0, usize::MAX, GAP_TERM_BELOW);
            assert!(
                !check.is_consistent(),
                "block {block}: single precision not flagged"
            );
            if block == 120 {
                let (_, check) = posterior_scaled_f64(&emis, n, n, &model, 0.0, usize::MAX);
                assert!(!check.is_consistent(), "double precision not flagged");
            }
            let (sparse, _) = posterior(&mut ws, n, n, &model, 0.0, usize::MAX);
            let got = dense(&sparse, n, n);
            let middle = 5 + block / 2;
            for cell in [middle * n + middle + block, (middle + block) * n + middle] {
                assert!(
                    (got[cell] - 0.5).abs() < 0.02,
                    "block {block}: {}",
                    got[cell]
                );
            }
            let worst = got
                .iter()
                .zip(&expected)
                .map(|(got, want)| (got - want).abs())
                .fold(0.0f64, f64::max);
            assert!(
                worst < 2e-3,
                "block {block}: largest posterior error {worst}"
            );
        }
    }

    /// The smallest emissions and flank weight that the settings allow: both
    /// alignments of a 1 x 2 pair keep their weight in the unscaled first row.
    #[test]
    fn smallest_supported_emissions_keep_both_alignments() {
        let model = PairModel {
            d1: 0.012,
            e1: 0.397,
            d2: 0.008,
            e2: 0.899,
            t_open: 1e-6,
            t_ext: 0.995,
            t_long: 0.0,
            t_long_ext: 0.999,
        };
        let emis = [2.0 * EMISSION_RANGE.0, EMISSION_RANGE.0];
        let mut ws = Workspace::default();
        ws.emissions_mut(1, 2).copy_from_slice(&emis);
        let (sparse, _) = posterior(&mut ws, 1, 2, &model, 0.0, usize::MAX);
        let got = dense(&sparse, 1, 2);
        assert!((got[0] - 2.0 / 3.0).abs() < 1e-4, "first {}", got[0]);
        assert!((got[1] - 1.0 / 3.0).abs() < 1e-4, "second {}", got[1]);
    }

    /// An insertion of 40 residues in the first sequence: its rows are in a
    /// gap with probability near one, over several blocks of recomputed gap
    /// rows, and the row test must still see a total of one.
    #[test]
    fn long_insertion_keeps_every_row_complete() {
        let model = PairModel {
            d1: 0.012,
            e1: 0.397,
            d2: 0.008,
            e2: 0.899,
            t_open: 0.2,
            t_ext: 0.995,
            t_long: 0.0,
            t_long_ext: 0.999,
        };
        let (n, m) = (120usize, 80usize);
        let mut emis = vec![(-2.75f32).exp(); n * m];
        for k in 0..40 {
            emis[k * m + k] = 6.0f32.exp();
            emis[(80 + k) * m + 40 + k] = 6.0f32.exp();
        }
        let expected = log_space_posterior(n, m, &emis, model);
        let mut ws = Workspace::default();
        ws.emissions_mut(n, m).copy_from_slice(&emis);
        let (sparse, check) =
            posterior_scaled(&mut ws, n, m, &model, 0.0, usize::MAX, f64::INFINITY);
        assert!(check.worst_row < 1e-3, "row deviation {}", check.worst_row);
        let (_, lazy) = posterior_scaled(&mut ws, n, m, &model, 0.0, usize::MAX, GAP_TERM_BELOW);
        assert!(lazy.is_consistent(), "row deviation {}", lazy.worst_row);
        let got = dense(&sparse, n, m);
        // Residue 60 of the insertion has no partner; its neighbours on both
        // sides of the insertion are aligned.
        assert!(got[60 * m..61 * m].iter().sum::<f64>() < 0.05);
        assert!(got[39 * m + 39] > 0.9 && got[80 * m + 40] > 0.9);
        let worst = got
            .iter()
            .zip(&expected)
            .map(|(got, want)| (got - want).abs())
            .fold(0.0f64, f64::max);
        assert!(worst < 2e-3, "largest posterior error {worst}");
    }

    #[test]
    fn peaked_emissions_match_log_space_reference() {
        let mut rng = Lcg(23);
        for (case, &(n, m)) in [(90usize, 120usize), (150, 110), (200, 200)]
            .iter()
            .enumerate()
        {
            let model = PairModel {
                d1: 0.012,
                e1: 0.397,
                d2: 0.008,
                e2: 0.899,
                t_open: 0.2,
                t_ext: 0.995,
                t_long: 0.0,
                t_long_ext: 0.999,
            };
            // Background odds around e^-2.75, a diagonal of odds around e^8,
            // and a second, shifted diagonal as a competing repeat.
            let mut emis: Vec<f32> = (0..n * m)
                .map(|_| (-2.75 + 3.0 * rng.next()).exp())
                .collect();
            for i in 0..n.min(m) {
                emis[i * m + i] = (6.0 + 3.0 * rng.next()).exp();
                let shifted = (i + m / 2) % m;
                emis[i * m + shifted] = (5.0 + 3.0 * rng.next()).exp();
            }
            let expected = log_space_posterior(n, m, &emis, model);
            let mut ws = Workspace::default();
            ws.emissions_mut(n, m).copy_from_slice(&emis);
            let (sparse, check) =
                posterior_scaled(&mut ws, n, m, &model, 0.0, usize::MAX, GAP_TERM_BELOW);
            assert!(
                check.is_consistent(),
                "case {case}: scaled recursion flagged"
            );
            let worst = dense(&sparse, n, m)
                .iter()
                .zip(&expected)
                .map(|(got, want)| (got - want).abs())
                .fold(0.0f64, f64::max);
            assert!(worst < 2e-3, "case {case}: largest posterior error {worst}");
        }
    }

    #[test]
    fn long_pair_stays_finite_and_rows_sum_to_at_most_one() {
        let mut rng = Lcg(11);
        let (n, m) = (700, 900);
        let model = PairModel {
            d1: 0.012,
            e1: 0.4,
            d2: 0.008,
            e2: 0.9,
            t_open: 0.2,
            t_ext: 0.95,
            t_long: 0.05,
            t_long_ext: 0.999,
        };
        let mut ws = Workspace::default();
        for value in ws.emissions_mut(n, m).iter_mut() {
            *value = 0.3 + 1.2 * rng.next();
        }
        // A strong diagonal makes the true alignment unambiguous.
        for i in 0..n {
            ws.emis[i * m + i + 100] = 12.0;
        }
        let (sparse, log_z) = posterior(&mut ws, n, m, &model, 0.01, usize::MAX);
        assert!(log_z.is_finite());
        let mut on_diagonal = 0;
        for i in 0..n {
            let (cols, vals) = sparse.row(i);
            let row_sum: f32 = vals.iter().sum();
            assert!(row_sum <= 1.0 + 1e-3, "row {i} sums to {row_sum}");
            assert!(vals.iter().all(|v| v.is_finite()));
            if cols
                .iter()
                .zip(vals)
                .any(|(&c, &v)| c as usize == i + 100 && v > 0.9)
            {
                on_diagonal += 1;
            }
        }
        assert!(
            on_diagonal > n * 95 / 100,
            "only {on_diagonal} confident diagonal cells"
        );
    }
}
