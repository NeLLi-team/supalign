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

use crate::sparse::SparseMat;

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
    /// Weight of each further flank residue.
    pub t_ext: f32,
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

    /// Weight of an unaligned flank of each length `0..=len`.
    fn flank_weights(&self, len: usize) -> Vec<f32> {
        let mut weights = Vec::with_capacity(len + 1);
        weights.push(1.0f32);
        let mut w = self.t_open as f64;
        for _ in 0..len {
            weights.push(w.max(FLANK_FLOOR) as f32);
            w *= self.t_ext as f64;
        }
        weights
    }
}

/// Reusable buffers for one thread.
#[derive(Default)]
pub struct Workspace {
    emis: Vec<f32>,
    fmat: Vec<f32>,
    rows: [Vec<f32>; 12],
    log_s: Vec<f64>,
    log_z_terms: Vec<f64>,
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

/// Smallest row sum treated as non-zero when rescaling.
const TINY: f32 = 1e-30;

#[inline]
fn sum(values: &[f32]) -> f32 {
    let mut acc = [0.0f32; 8];
    let chunks = values.chunks_exact(8);
    let tail = chunks.remainder();
    for chunk in chunks {
        for k in 0..8 {
            acc[k] += chunk[k];
        }
    }
    acc.iter().sum::<f32>() + tail.iter().sum::<f32>()
}

#[inline]
fn dot(a: &[f32], b: &[f32]) -> f32 {
    let mut acc = [0.0f32; 8];
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut k = 0;
    while k + 8 <= n {
        for l in 0..8 {
            acc[l] += a[k + l] * b[k + l];
        }
        k += 8;
    }
    let mut total = acc.iter().sum::<f32>();
    while k < n {
        total += a[k] * b[k];
        k += 1;
    }
    total
}

/// Compute the posterior match matrix of a pair whose emission odds are in the
/// workspace. Entries below `cutoff` are dropped. Returns the matrix and the
/// natural log of the partition function.
pub fn posterior(
    ws: &mut Workspace,
    n: usize,
    m: usize,
    model: &PairModel,
    cutoff: f32,
    row_cap: usize,
) -> (SparseMat, f64) {
    assert!(n > 0 && m > 0, "empty sequence");
    assert_eq!(ws.emis.len(), n * m, "emissions not filled for this pair");
    let width = m + 2;
    for row in ws.rows.iter_mut() {
        row.clear();
        row.resize(width, 0.0);
    }
    ws.fmat.clear();
    ws.fmat.resize((n + 1) * (m + 1), 0.0);
    ws.log_s.clear();
    ws.log_s.resize(n + 2, 0.0);
    ws.log_z_terms.clear();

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

    let [g1p, g2p, x1p, x2p, g1c, g2c, x1c, x2c, we, base, bx1, bx2] = &mut ws.rows;

    // ---- forward ----
    let mut inv = 1.0f32;
    for i in 1..=n {
        let start_i = (tw_x[i - 1] as f64 * (-ws.log_s[i]).exp()) as f32;
        let (head, tail) = ws.fmat.split_at_mut(i * (m + 1));
        let pm = &head[(i - 1) * (m + 1)..];
        let cm = &mut tail[..m + 1];
        let em = &ws.emis[(i - 1) * m..i * m];
        let (amm, a1, a2) = (a_mm * inv, a_1m * inv, a_2m * inv);
        let (d1v, e1v, d2v, e2v) = (d1 * inv, e1 * inv, d2 * inv, e2 * inv);
        {
            let pm_diag = &pm[..m];
            let pm_up = &pm[1..m + 1];
            let g1d = &g1p[..m];
            let g2d = &g2p[..m];
            let x1u = &x1p[1..m + 1];
            let x2u = &x2p[1..m + 1];
            let sy = &start_y[1..m + 1];
            let cm_out = &mut cm[1..m + 1];
            let x1_out = &mut x1c[1..m + 1];
            let x2_out = &mut x2c[1..m + 1];
            for j in 0..m {
                let diag = amm * pm_diag[j] + a1 * g1d[j] + a2 * g2d[j] + start_i * sy[j];
                cm_out[j] = em[j] * diag;
                x1_out[j] = d1v * pm_up[j] + e1v * x1u[j];
                x2_out[j] = d2v * pm_up[j] + e2v * x2u[j];
            }
        }
        let (mut y1, mut y2) = (0.0f32, 0.0f32);
        for j in 1..=m {
            y1 = d1 * cm[j - 1] + e1 * y1;
            y2 = d2 * cm[j - 1] + e2 * y2;
            g1c[j] = x1c[j] + y1;
            g2c[j] = x2c[j] + y2;
        }
        let z_row = dot(&cm[1..m + 1], &end_y[1..m + 1]);
        if z_row > 0.0 {
            ws.log_z_terms.push((z_row as f64 * tw_x[n - i] as f64).ln() + ws.log_s[i]);
        }
        let mut c = sum(&cm[1..m + 1]) + sum(&x1c[1..m + 1]) + sum(&x2c[1..m + 1]);
        if !(c > TINY) {
            c = 1.0;
        }
        ws.log_s[i + 1] = ws.log_s[i] + (c as f64).ln();
        inv = 1.0 / c;
        std::mem::swap(g1p, g1c);
        std::mem::swap(g2p, g2c);
        std::mem::swap(x1p, x1c);
        std::mem::swap(x2p, x2c);
    }
    let log_z = log_sum_exp(&ws.log_z_terms);

    // ---- backward, emitting posterior rows from the last to the first ----
    // Reuse the forward row buffers: bm/nm live in g1c/g1p, next-row gaps in x1p/x2p.
    let (bm, nm, nx1, nx2) = (g1c, g1p, x1p, x2p);
    for buffer in [&mut *bm, &mut *nm, &mut *nx1, &mut *nx2, &mut *we] {
        buffer.iter_mut().for_each(|v| *v = 0.0);
    }
    ws.tmp_col.clear();
    ws.tmp_val.clear();
    ws.row_start.clear();
    ws.row_start.resize(n + 2, 0);
    let mut log_r = 0.0f64;
    inv = 1.0;
    for i in (1..=n).rev() {
        if i < n {
            let en = &ws.emis[i * m..(i + 1) * m];
            let nm_in = &nm[1..m + 1];
            let we_out = &mut we[1..m + 1];
            for j in 0..m {
                we_out[j] = en[j] * nm_in[j] * inv;
            }
        }
        let end_i = (tw_x[n - i] as f64 * (-log_r).exp()) as f32;
        let (e1v, e2v, d1v, d2v) = (e1 * inv, e2 * inv, d1 * inv, d2 * inv);
        {
            let t = &we[2..m + 2];
            let nx1_in = &nx1[1..m + 1];
            let nx2_in = &nx2[1..m + 1];
            let ey = &end_y[1..m + 1];
            let bx1_out = &mut bx1[1..m + 1];
            let bx2_out = &mut bx2[1..m + 1];
            let base_out = &mut base[1..m + 1];
            for j in 0..m {
                bx1_out[j] = a_1m * t[j] + e1v * nx1_in[j];
                bx2_out[j] = a_2m * t[j] + e2v * nx2_in[j];
                base_out[j] =
                    end_i * ey[j] + a_mm * t[j] + d1v * nx1_in[j] + d2v * nx2_in[j];
            }
        }
        let (mut y1, mut y2) = (0.0f32, 0.0f32);
        for j in (1..=m).rev() {
            bm[j] = base[j] + d1 * y1 + d2 * y2;
            let t = we[j + 1];
            y1 = a_1m * t + e1 * y1;
            y2 = a_2m * t + e2 * y2;
        }
        // Posterior of row i.
        let k = (ws.log_s[i] + log_r - log_z).exp();
        let fm = &ws.fmat[i * (m + 1)..(i + 1) * (m + 1)];
        ws.row_start[i] = ws.tmp_col.len() as u32;
        let threshold = cutoff as f64 / k;
        for j in 1..=m {
            let raw = fm[j] as f64 * bm[j] as f64;
            if raw >= threshold && raw > 0.0 {
                ws.tmp_col.push((j - 1) as u32);
                ws.tmp_val.push((raw * k).min(1.0) as f32);
            }
        }
        let mut r = sum(&bm[1..m + 1]) + sum(&bx1[1..m + 1]) + sum(&bx2[1..m + 1]);
        if !(r > TINY) {
            r = 1.0;
        }
        log_r += (r as f64).ln();
        inv = 1.0 / r;
        std::mem::swap(bm, nm);
        std::mem::swap(bx1, nx1);
        std::mem::swap(bx2, nx2);
    }
    ws.row_start[n + 1] = 0;

    // Rows were produced last to first; copy them into row order.
    let mut out = SparseMat::with_rows(n, m);
    out.col.reserve(ws.tmp_col.len());
    out.val.reserve(ws.tmp_val.len());
    for i in 1..=n {
        let start = ws.row_start[i] as usize;
        let end = if i == 1 { ws.tmp_col.len() } else { ws.row_start[i - 1] as usize };
        out.col.extend_from_slice(&ws.tmp_col[start..end]);
        out.val.extend_from_slice(&ws.tmp_val[start..end]);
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
                let total =
                    weight * self.tw_x[self.n - i] as f64 * self.tw_y[self.m - j] as f64;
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
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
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
            };
            let emis: Vec<f32> = (0..n * m).map(|_| 0.1 + 6.0 * rng.next()).collect();
            let (expected, z) = brute_force(n, m, &emis, model);
            let mut ws = Workspace::default();
            ws.emissions_mut(n, m).copy_from_slice(&emis);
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

    #[test]
    fn long_pair_stays_finite_and_rows_sum_to_at_most_one() {
        let mut rng = Lcg(11);
        let (n, m) = (700, 900);
        let model =
            PairModel { d1: 0.012, e1: 0.4, d2: 0.008, e2: 0.9, t_open: 0.2, t_ext: 0.95 };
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
            if cols.iter().zip(vals).any(|(&c, &v)| c as usize == i + 100 && v > 0.9) {
                on_diagonal += 1;
            }
        }
        assert!(on_diagonal > n * 95 / 100, "only {on_diagonal} confident diagonal cells");
    }
}
