//! Inner loops of the dynamic programmes, over `f32` slices.
//!
//! Every kernel exists twice: a portable version, and an AVX2 + FMA version
//! that is selected at compile time when the target supports it (the default
//! build targets x86-64-v3). The compiler does not vectorise the portable
//! loops reliably once they touch many arrays, hence the explicit versions.
//! Unit tests compare both on random input.

/// `out[j] = e[j] * (a * x[j] + b * y[j] + c * z[j] + d * w[j])`.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn lin4_mul(
    out: &mut [f32],
    e: &[f32],
    a: f32,
    x: &[f32],
    b: f32,
    y: &[f32],
    c: f32,
    z: &[f32],
    d: f32,
    w: &[f32],
) {
    let n = out.len();
    assert!(e.len() >= n && x.len() >= n && y.len() >= n && z.len() >= n && w.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: all slices hold at least `n` elements (asserted above) and the
    // required CPU features are enabled for this build.
    unsafe {
        avx2::lin4_mul(out, e, a, x, b, y, c, z, d, w)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::lin4_mul(out, e, a, x, b, y, c, z, d, w)
}

/// `out[j] = a * x[j] + b * y[j] + c * z[j] + d * w[j]`.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn lin4(
    out: &mut [f32],
    a: f32,
    x: &[f32],
    b: f32,
    y: &[f32],
    c: f32,
    z: &[f32],
    d: f32,
    w: &[f32],
) {
    let n = out.len();
    assert!(x.len() >= n && y.len() >= n && z.len() >= n && w.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::lin4(out, a, x, b, y, c, z, d, w)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::lin4(out, a, x, b, y, c, z, d, w)
}

/// `out[j] = a * x[j] + b * y[j] + z[j]`.
#[inline]
pub fn lin2_add(out: &mut [f32], a: f32, x: &[f32], b: f32, y: &[f32], z: &[f32]) {
    let n = out.len();
    assert!(x.len() >= n && y.len() >= n && z.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::lin2_add(out, a, x, b, y, z)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::lin2_add(out, a, x, b, y, z)
}

/// `out[j] = a * x[j] + b * y[j]`.
#[inline]
pub fn lin2(out: &mut [f32], a: f32, x: &[f32], b: f32, y: &[f32]) {
    let n = out.len();
    assert!(x.len() >= n && y.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::lin2(out, a, x, b, y)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::lin2(out, a, x, b, y)
}

/// `out[j] = x[j] * y[j] * s`.
#[inline]
pub fn mul_scaled(out: &mut [f32], x: &[f32], y: &[f32], s: f32) {
    let n = out.len();
    assert!(x.len() >= n && y.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::mul_scaled(out, x, y, s)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::mul_scaled(out, x, y, s)
}

/// `out[j] += c * x[j]`.
#[inline]
pub fn axpy(out: &mut [f32], c: f32, x: &[f32]) {
    assert!(x.len() >= out.len());
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::axpy(out, c, x)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::axpy(out, c, x)
}

/// `out[j] += c[0] * x0[j] + c[1] * x1[j] + c[2] * x2[j] + c[3] * x3[j]`.
#[inline]
pub fn axpy4(out: &mut [f32], c: [f32; 4], x0: &[f32], x1: &[f32], x2: &[f32], x3: &[f32]) {
    let n = out.len();
    assert!(x0.len() >= n && x1.len() >= n && x2.len() >= n && x3.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::axpy4(out, c, x0, x1, x2, x3)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::axpy4(out, c, x0, x1, x2, x3)
}

/// `out[j] *= x[j]`.
#[inline]
pub fn mul_in_place(out: &mut [f32], x: &[f32]) {
    assert!(x.len() >= out.len());
    for (o, &v) in out.iter_mut().zip(x) {
        *o *= v;
    }
}

/// Matrix product with a transposed right factor, plus bias:
/// `out[r][j] = dot(a[r], w[j]) + bias[j]`, where `a` is `rows x n_in`,
/// `w` is `n_out x n_in` and `out` is `rows x n_out`, all row-major.
/// Pass an empty `bias` for none.
///
/// Blocked for the cache: a block of `w` rows times a slice of the columns
/// stays in the second-level cache while groups of eight rows of `a`, which
/// fit the first-level cache, run eight dot products side by side against it.
pub fn matmul_bt(a: &[f32], w: &[f32], bias: &[f32], n_in: usize, n_out: usize, out: &mut [f32]) {
    let rows = a.len() / n_in;
    assert_eq!(a.len(), rows * n_in);
    assert_eq!(w.len(), n_out * n_in);
    assert_eq!(out.len(), rows * n_out);
    assert!(bias.is_empty() || bias.len() == n_out);
    const COLS: usize = 512;
    const W_ROWS: usize = 96;
    for (r, row) in out.chunks_exact_mut(n_out).enumerate() {
        let _ = r;
        if bias.is_empty() {
            row.iter_mut().for_each(|v| *v = 0.0);
        } else {
            row.copy_from_slice(bias);
        }
    }
    let mut j0 = 0;
    while j0 < n_out {
        let j1 = (j0 + W_ROWS).min(n_out);
        let mut k0 = 0;
        while k0 < n_in {
            let len = COLS.min(n_in - k0);
            let mut r = 0;
            while r < rows {
                let count = 8.min(rows - r);
                let block = &a[r * n_in..(r + count) * n_in];
                for j in j0..j1 {
                    let w_part = &w[j * n_in + k0..j * n_in + k0 + len];
                    let dots = dot_rows(block, n_in, k0, w_part);
                    for (k, &value) in dots.iter().take(count).enumerate() {
                        out[(r + k) * n_out + j] += value;
                    }
                }
                r += count;
            }
            k0 += len;
        }
        j0 = j1;
    }
}

/// Dot products of `w` with the columns `at..at + w.len()` of up to eight
/// consecutive rows of `block` (rows are `stride` long); unused slots are zero.
#[inline]
fn dot_rows(block: &[f32], stride: usize, at: usize, w: &[f32]) -> [f32; 8] {
    let count = block.len() / stride;
    debug_assert!(count <= 8 && at + w.len() <= stride);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: `block` holds `count` rows of `stride` values and the columns
    // `at..at + w.len()` lie inside a row; CPU features enabled for this build.
    unsafe {
        avx2::dot_rows(block, stride, at, count, w)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    {
        let mut out = [0.0f32; 8];
        for (k, row) in block.chunks_exact(stride).enumerate() {
            out[k] = portable::dot(&row[at..at + w.len()], w);
        }
        out
    }
}

/// A weight matrix (`n_out x n_in`) laid out for `matmul_packed`: output
/// columns in blocks of 16, and inside a block one group of 16 values per
/// input column, so the inner loop reads the weights sequentially.
#[derive(Clone, Copy)]
pub struct PackedWeights<'a> {
    pub n_in: usize,
    pub n_out: usize,
    pub data: &'a [f32],
}

/// Output columns per block and rows per group of the packed kernel.
const PACK_COLS: usize = 16;
const PACK_ROWS: usize = 6;

/// Number of values of the packed layout of an `n_out x n_in` matrix.
pub fn packed_len(n_in: usize, n_out: usize) -> usize {
    n_out.div_ceil(PACK_COLS) * n_in * PACK_COLS
}

/// Pack a row-major `n_out x n_in` matrix into `out` (`packed_len` values).
pub fn pack_weights(w: &[f32], n_in: usize, n_out: usize, out: &mut [f32]) {
    assert_eq!(w.len(), n_in * n_out);
    assert_eq!(out.len(), packed_len(n_in, n_out));
    out.iter_mut().for_each(|v| *v = 0.0);
    for j in 0..n_out {
        let (block, lane) = (j / PACK_COLS, j % PACK_COLS);
        for k in 0..n_in {
            out[(block * n_in + k) * PACK_COLS + lane] = w[j * n_in + k];
        }
    }
}

/// `out[r][j] = dot(a[r], w[j]) + bias[j]` with packed weights; same result
/// as `matmul_bt`, about twice as fast for large matrices.
///
/// The inner kernel updates a 6 x 16 tile of the output per input column:
/// two vector loads of weights, six broadcast scalars of `a`, twelve
/// multiply-adds. Loops are ordered so that a block of weights and the packed
/// rows of `a` both stay in the second-level cache.
pub fn matmul_packed(a: &[f32], w: PackedWeights, bias: &[f32], out: &mut [f32]) {
    let (n_in, n_out) = (w.n_in, w.n_out);
    let rows = a.len() / n_in;
    assert_eq!(a.len(), rows * n_in);
    assert_eq!(out.len(), rows * n_out);
    assert!(bias.is_empty() || bias.len() == n_out);
    for row in out.chunks_exact_mut(n_out) {
        if bias.is_empty() {
            row.iter_mut().for_each(|v| *v = 0.0);
        } else {
            row.copy_from_slice(bias);
        }
    }
    const K_BLOCK: usize = 480;
    const J_SUPER: usize = 6;
    let groups = rows.div_ceil(PACK_ROWS);
    let blocks = n_out.div_ceil(PACK_COLS);
    let mut packed_a = vec![0.0f32; groups * K_BLOCK.min(n_in) * PACK_ROWS];
    let mut k0 = 0;
    while k0 < n_in {
        let k_len = K_BLOCK.min(n_in - k0);
        // Interleave each group of six rows: six values per input column.
        for g in 0..groups {
            let target = &mut packed_a[g * k_len * PACK_ROWS..(g + 1) * k_len * PACK_ROWS];
            for r in 0..PACK_ROWS {
                let row = g * PACK_ROWS + r;
                if row < rows {
                    let source = &a[row * n_in + k0..row * n_in + k0 + k_len];
                    for (k, &value) in source.iter().enumerate() {
                        target[k * PACK_ROWS + r] = value;
                    }
                } else {
                    for k in 0..k_len {
                        target[k * PACK_ROWS + r] = 0.0;
                    }
                }
            }
        }
        let mut b0 = 0;
        while b0 < blocks {
            let b1 = (b0 + J_SUPER).min(blocks);
            for g in 0..groups {
                let a_group = &packed_a[g * k_len * PACK_ROWS..(g + 1) * k_len * PACK_ROWS];
                let row0 = g * PACK_ROWS;
                let n_rows = PACK_ROWS.min(rows - row0);
                for block in b0..b1 {
                    let base = (block * n_in + k0) * PACK_COLS;
                    let w_block = &w.data[base..base + k_len * PACK_COLS];
                    let tile = tile_6x16(a_group, w_block, k_len);
                    let j0 = block * PACK_COLS;
                    let n_cols = PACK_COLS.min(n_out - j0);
                    for r in 0..n_rows {
                        let target =
                            &mut out[(row0 + r) * n_out + j0..(row0 + r) * n_out + j0 + n_cols];
                        for (slot, &value) in target.iter_mut().zip(&tile[r][..n_cols]) {
                            *slot += value;
                        }
                    }
                }
            }
            b0 = b1;
        }
        k0 += k_len;
    }
}

/// `tile[r][c] = sum over k of a[k * 6 + r] * w[k * 16 + c]`.
#[inline]
fn tile_6x16(a: &[f32], w: &[f32], k_len: usize) -> [[f32; PACK_COLS]; PACK_ROWS] {
    debug_assert!(a.len() >= k_len * PACK_ROWS && w.len() >= k_len * PACK_COLS);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: both slices cover `k_len` groups (checked above in debug builds,
    // guaranteed by the caller's slicing); CPU features enabled for this build.
    unsafe {
        avx2::tile_6x16(a.as_ptr(), w.as_ptr(), k_len)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    {
        let mut tile = [[0.0f32; PACK_COLS]; PACK_ROWS];
        for k in 0..k_len {
            for r in 0..PACK_ROWS {
                let scale = a[k * PACK_ROWS + r];
                for c in 0..PACK_COLS {
                    tile[r][c] += scale * w[k * PACK_COLS + c];
                }
            }
        }
        tile
    }
}

/// Exact GELU, `0.5 x (1 + erf(x / sqrt 2))`, in place (absolute error below 1e-4).
pub fn gelu_in_place(x: &mut [f32]) {
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: CPU features enabled for this build; the function stays inside `x`.
    unsafe {
        avx2::gelu_in_place(x)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    x.iter_mut().for_each(|v| *v = portable::gelu(*v))
}

/// Sum of `w[j] * max(a[j], b[j])` over all `j`.
#[inline]
pub fn weighted_max_sum(w: &[f32], a: &[f32], b: &[f32]) -> f32 {
    let n = w.len();
    assert!(a.len() >= n && b.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::weighted_max_sum(w, a, b)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::weighted_max_sum(w, a, b)
}

/// Sum of `x[j] + y[j] + z[j]` over all `j`.
#[inline]
pub fn sum3(x: &[f32], y: &[f32], z: &[f32]) -> f32 {
    let n = x.len();
    assert!(y.len() >= n && z.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::sum3(x, y, z)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::sum3(x, y, z)
}

/// Dot product.
#[inline]
pub fn dot(x: &[f32], y: &[f32]) -> f32 {
    assert!(y.len() >= x.len());
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::dot(x, y)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::dot(x, y)
}

/// Sum of `x[j] * y[j] * z[j]` over all `j`.
#[inline]
pub fn dot3(x: &[f32], y: &[f32], z: &[f32]) -> f32 {
    let n = x.len();
    assert!(y.len() >= n && z.len() >= n);
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::dot3(x, y, z)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::dot3(x, y, z)
}

/// Left-to-right recurrence `out[j] = coeff * src[j] + e * out[j - 1]` with
/// `out[-1] = 0`.
///
/// Unrolled eight steps the recurrence becomes an eight-tap filter over `src`
/// plus one multiply-add per block of eight cells, so it no longer costs one
/// multiply-add of latency per cell.
#[inline]
pub fn scan_forward(src: &[f32], coeff: f32, e: f32, out: &mut [f32]) {
    assert_eq!(src.len(), out.len());
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: equal slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::scan_forward(src, coeff, e, out)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::scan_forward(src, coeff, e, out)
}

/// Right-to-left recurrence `out[j] = coeff * src[j] + e * out[j + 1]` with
/// `out[len] = 0`. Same block scheme as `scan_forward`.
#[inline]
pub fn scan_backward(src: &[f32], coeff: f32, e: f32, out: &mut [f32]) {
    assert_eq!(src.len(), out.len());
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: equal slice lengths asserted above; CPU features enabled for this build.
    unsafe {
        avx2::scan_backward(src, coeff, e, out)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    portable::scan_backward(src, coeff, e, out)
}

/// One bit per block of eight cells: set when some `x[j] * y[j] >= threshold`
/// in the block. Cells past the last full block are reported as one more block.
/// Calls `visit(start, end)` for every flagged block.
#[inline]
pub fn for_blocks_above(x: &[f32], y: &[f32], threshold: f32, mut visit: impl FnMut(usize, usize)) {
    let n = x.len();
    assert!(y.len() >= n);
    let mut j = 0;
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    {
        use std::arch::x86_64::*;
        // SAFETY: loads stay below `n`, which both slices cover; CPU features
        // are enabled for this build.
        unsafe {
            let limit = _mm256_set1_ps(threshold);
            while j + 8 <= n {
                let product = _mm256_mul_ps(
                    _mm256_loadu_ps(x.as_ptr().add(j)),
                    _mm256_loadu_ps(y.as_ptr().add(j)),
                );
                if _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GE_OQ>(product, limit)) != 0 {
                    visit(j, j + 8);
                }
                j += 8;
            }
        }
    }
    while j < n {
        let end = (j + 8).min(n);
        if x[j..end]
            .iter()
            .zip(&y[j..end])
            .any(|(a, b)| a * b >= threshold)
        {
            visit(j, end);
        }
        j = end;
    }
}

/// `x[j] = exp(x[j])` with a relative error below 2e-4.
#[inline]
pub fn exp_in_place(x: &mut [f32]) {
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    ))]
    // SAFETY: CPU features enabled for this build; the function stays inside `x`.
    unsafe {
        avx2::exp_in_place(x)
    }
    #[cfg(not(all(
        target_arch = "x86_64",
        target_feature = "avx2",
        target_feature = "fma"
    )))]
    x.iter_mut().for_each(|v| *v = portable::exp(*v))
}

/// Scalar `exp` with the same approximation as `exp_in_place`.
#[inline]
pub fn fast_exp(x: f32) -> f32 {
    portable::exp(x)
}

/// Portable reference versions.
pub mod portable {
    #[allow(clippy::too_many_arguments)]
    pub fn lin4_mul(
        out: &mut [f32],
        e: &[f32],
        a: f32,
        x: &[f32],
        b: f32,
        y: &[f32],
        c: f32,
        z: &[f32],
        d: f32,
        w: &[f32],
    ) {
        for j in 0..out.len() {
            out[j] = e[j] * (a * x[j] + b * y[j] + c * z[j] + d * w[j]);
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn lin4(
        out: &mut [f32],
        a: f32,
        x: &[f32],
        b: f32,
        y: &[f32],
        c: f32,
        z: &[f32],
        d: f32,
        w: &[f32],
    ) {
        for j in 0..out.len() {
            out[j] = a * x[j] + b * y[j] + c * z[j] + d * w[j];
        }
    }

    pub fn lin2_add(out: &mut [f32], a: f32, x: &[f32], b: f32, y: &[f32], z: &[f32]) {
        for j in 0..out.len() {
            out[j] = a * x[j] + b * y[j] + z[j];
        }
    }

    pub fn lin2(out: &mut [f32], a: f32, x: &[f32], b: f32, y: &[f32]) {
        for j in 0..out.len() {
            out[j] = a * x[j] + b * y[j];
        }
    }

    pub fn mul_scaled(out: &mut [f32], x: &[f32], y: &[f32], s: f32) {
        for j in 0..out.len() {
            out[j] = x[j] * y[j] * s;
        }
    }

    pub fn axpy(out: &mut [f32], c: f32, x: &[f32]) {
        for (o, &v) in out.iter_mut().zip(x) {
            *o += c * v;
        }
    }

    pub fn axpy4(out: &mut [f32], c: [f32; 4], x0: &[f32], x1: &[f32], x2: &[f32], x3: &[f32]) {
        for j in 0..out.len() {
            out[j] += c[0] * x0[j] + c[1] * x1[j] + c[2] * x2[j] + c[3] * x3[j];
        }
    }

    pub fn weighted_max_sum(w: &[f32], a: &[f32], b: &[f32]) -> f32 {
        let mut total = 0.0f32;
        for j in 0..w.len() {
            total += w[j] * a[j].max(b[j]);
        }
        total
    }

    pub fn sum3(x: &[f32], y: &[f32], z: &[f32]) -> f32 {
        let mut total = 0.0f64;
        for j in 0..x.len() {
            total += (x[j] + y[j] + z[j]) as f64;
        }
        total as f32
    }

    pub fn dot(x: &[f32], y: &[f32]) -> f32 {
        let mut total = 0.0f64;
        for j in 0..x.len() {
            total += (x[j] * y[j]) as f64;
        }
        total as f32
    }

    pub fn dot3(x: &[f32], y: &[f32], z: &[f32]) -> f32 {
        let mut total = 0.0f64;
        for j in 0..x.len() {
            total += (x[j] * y[j] * z[j]) as f64;
        }
        total as f32
    }

    pub fn scan_forward(src: &[f32], coeff: f32, e: f32, out: &mut [f32]) {
        let mut carry = 0.0f32;
        for j in 0..src.len() {
            carry = coeff * src[j] + e * carry;
            out[j] = carry;
        }
    }

    pub fn scan_backward(src: &[f32], coeff: f32, e: f32, out: &mut [f32]) {
        let mut carry = 0.0f32;
        for j in (0..src.len()).rev() {
            carry = coeff * src[j] + e * carry;
            out[j] = carry;
        }
    }

    /// GELU with the Abramowitz-Stegun 7.1.26 error function.
    #[inline]
    pub fn gelu(x: f32) -> f32 {
        let z = x.abs() * std::f32::consts::FRAC_1_SQRT_2;
        let t = 1.0 / (1.0 + 0.327_591_1 * z);
        let poly = t
            * (0.254_829_6
                + t * (-0.284_496_74 + t * (1.421_413_7 + t * (-1.453_152 + t * 1.061_405_4))));
        let erf = 1.0 - poly * exp(-z * z);
        0.5 * x * (1.0 + erf.copysign(x))
    }

    #[inline]
    pub fn exp(x: f32) -> f32 {
        let t = x.clamp(-40.0, 40.0) * std::f32::consts::LOG2_E;
        let k = t.floor();
        let f = t - k;
        let poly = 1.0
            + f * (std::f32::consts::LN_2
                + f * (0.240_226_5 + f * (0.055_504_1 + f * (0.009_618_1 + f * 0.001_333_4))));
        poly * f32::from_bits(((k as i32 + 127) as u32) << 23)
    }
}

#[cfg(all(
    target_arch = "x86_64",
    target_feature = "avx2",
    target_feature = "fma"
))]
mod avx2 {
    use std::arch::x86_64::*;

    #[inline(always)]
    unsafe fn load(slice: &[f32], j: usize) -> __m256 {
        _mm256_loadu_ps(slice.as_ptr().add(j))
    }

    #[inline(always)]
    unsafe fn store(slice: &mut [f32], j: usize, value: __m256) {
        _mm256_storeu_ps(slice.as_mut_ptr().add(j), value)
    }

    #[inline(always)]
    unsafe fn horizontal_sum(v: __m256) -> f32 {
        let low = _mm256_castps256_ps128(v);
        let high = _mm256_extractf128_ps::<1>(v);
        let sum = _mm_add_ps(low, high);
        let sum = _mm_add_ps(sum, _mm_movehl_ps(sum, sum));
        _mm_cvtss_f32(_mm_add_ss(sum, _mm_shuffle_ps::<1>(sum, sum)))
    }

    #[allow(clippy::too_many_arguments)]
    pub unsafe fn lin4_mul(
        out: &mut [f32],
        e: &[f32],
        a: f32,
        x: &[f32],
        b: f32,
        y: &[f32],
        c: f32,
        z: &[f32],
        d: f32,
        w: &[f32],
    ) {
        let n = out.len();
        let (va, vb, vc, vd) = (
            _mm256_set1_ps(a),
            _mm256_set1_ps(b),
            _mm256_set1_ps(c),
            _mm256_set1_ps(d),
        );
        let mut j = 0;
        while j + 8 <= n {
            let inner = _mm256_fmadd_ps(
                va,
                load(x, j),
                _mm256_fmadd_ps(
                    vb,
                    load(y, j),
                    _mm256_fmadd_ps(vc, load(z, j), _mm256_mul_ps(vd, load(w, j))),
                ),
            );
            store(out, j, _mm256_mul_ps(load(e, j), inner));
            j += 8;
        }
        super::portable::lin4_mul(
            &mut out[j..],
            &e[j..],
            a,
            &x[j..],
            b,
            &y[j..],
            c,
            &z[j..],
            d,
            &w[j..],
        );
    }

    #[allow(clippy::too_many_arguments)]
    pub unsafe fn lin4(
        out: &mut [f32],
        a: f32,
        x: &[f32],
        b: f32,
        y: &[f32],
        c: f32,
        z: &[f32],
        d: f32,
        w: &[f32],
    ) {
        let n = out.len();
        let (va, vb, vc, vd) = (
            _mm256_set1_ps(a),
            _mm256_set1_ps(b),
            _mm256_set1_ps(c),
            _mm256_set1_ps(d),
        );
        let mut j = 0;
        while j + 8 <= n {
            let value = _mm256_fmadd_ps(
                va,
                load(x, j),
                _mm256_fmadd_ps(
                    vb,
                    load(y, j),
                    _mm256_fmadd_ps(vc, load(z, j), _mm256_mul_ps(vd, load(w, j))),
                ),
            );
            store(out, j, value);
            j += 8;
        }
        super::portable::lin4(
            &mut out[j..],
            a,
            &x[j..],
            b,
            &y[j..],
            c,
            &z[j..],
            d,
            &w[j..],
        );
    }

    pub unsafe fn lin2_add(out: &mut [f32], a: f32, x: &[f32], b: f32, y: &[f32], z: &[f32]) {
        let n = out.len();
        let (va, vb) = (_mm256_set1_ps(a), _mm256_set1_ps(b));
        let mut j = 0;
        while j + 8 <= n {
            let value =
                _mm256_fmadd_ps(va, load(x, j), _mm256_fmadd_ps(vb, load(y, j), load(z, j)));
            store(out, j, value);
            j += 8;
        }
        super::portable::lin2_add(&mut out[j..], a, &x[j..], b, &y[j..], &z[j..]);
    }

    pub unsafe fn lin2(out: &mut [f32], a: f32, x: &[f32], b: f32, y: &[f32]) {
        let n = out.len();
        let (va, vb) = (_mm256_set1_ps(a), _mm256_set1_ps(b));
        let mut j = 0;
        while j + 8 <= n {
            store(
                out,
                j,
                _mm256_fmadd_ps(va, load(x, j), _mm256_mul_ps(vb, load(y, j))),
            );
            j += 8;
        }
        super::portable::lin2(&mut out[j..], a, &x[j..], b, &y[j..]);
    }

    pub unsafe fn mul_scaled(out: &mut [f32], x: &[f32], y: &[f32], s: f32) {
        let n = out.len();
        let vs = _mm256_set1_ps(s);
        let mut j = 0;
        while j + 8 <= n {
            store(
                out,
                j,
                _mm256_mul_ps(_mm256_mul_ps(load(x, j), load(y, j)), vs),
            );
            j += 8;
        }
        super::portable::mul_scaled(&mut out[j..], &x[j..], &y[j..], s);
    }

    pub unsafe fn axpy(out: &mut [f32], c: f32, x: &[f32]) {
        let n = out.len();
        let vc = _mm256_set1_ps(c);
        let mut j = 0;
        while j + 16 <= n {
            let first = _mm256_fmadd_ps(vc, load(x, j), load(out, j));
            let second = _mm256_fmadd_ps(vc, load(x, j + 8), load(out, j + 8));
            store(out, j, first);
            store(out, j + 8, second);
            j += 16;
        }
        while j + 8 <= n {
            let value = _mm256_fmadd_ps(vc, load(x, j), load(out, j));
            store(out, j, value);
            j += 8;
        }
        super::portable::axpy(&mut out[j..], c, &x[j..]);
    }

    pub unsafe fn axpy4(
        out: &mut [f32],
        c: [f32; 4],
        x0: &[f32],
        x1: &[f32],
        x2: &[f32],
        x3: &[f32],
    ) {
        let n = out.len();
        let (c0, c1) = (_mm256_set1_ps(c[0]), _mm256_set1_ps(c[1]));
        let (c2, c3) = (_mm256_set1_ps(c[2]), _mm256_set1_ps(c[3]));
        let mut j = 0;
        while j + 8 <= n {
            // Two independent chains keep both multiply-add units busy.
            let first = _mm256_fmadd_ps(c0, load(x0, j), load(out, j));
            let second = _mm256_mul_ps(c1, load(x1, j));
            let first = _mm256_fmadd_ps(c2, load(x2, j), first);
            let second = _mm256_fmadd_ps(c3, load(x3, j), second);
            store(out, j, _mm256_add_ps(first, second));
            j += 8;
        }
        super::portable::axpy4(&mut out[j..], c, &x0[j..], &x1[j..], &x2[j..], &x3[j..]);
    }

    pub unsafe fn weighted_max_sum(w: &[f32], a: &[f32], b: &[f32]) -> f32 {
        let n = w.len();
        let mut acc = _mm256_setzero_ps();
        let mut j = 0;
        while j + 8 <= n {
            acc = _mm256_fmadd_ps(load(w, j), _mm256_max_ps(load(a, j), load(b, j)), acc);
            j += 8;
        }
        horizontal_sum(acc) + super::portable::weighted_max_sum(&w[j..], &a[j..], &b[j..])
    }

    pub unsafe fn sum3(x: &[f32], y: &[f32], z: &[f32]) -> f32 {
        let n = x.len();
        let mut acc = _mm256_setzero_ps();
        let mut j = 0;
        while j + 8 <= n {
            acc = _mm256_add_ps(
                acc,
                _mm256_add_ps(load(x, j), _mm256_add_ps(load(y, j), load(z, j))),
            );
            j += 8;
        }
        horizontal_sum(acc) + super::portable::sum3(&x[j..], &y[j..], &z[j..])
    }

    pub unsafe fn dot(x: &[f32], y: &[f32]) -> f32 {
        let n = x.len();
        let (mut acc0, mut acc1) = (_mm256_setzero_ps(), _mm256_setzero_ps());
        let mut j = 0;
        while j + 16 <= n {
            acc0 = _mm256_fmadd_ps(load(x, j), load(y, j), acc0);
            acc1 = _mm256_fmadd_ps(load(x, j + 8), load(y, j + 8), acc1);
            j += 16;
        }
        horizontal_sum(_mm256_add_ps(acc0, acc1)) + super::portable::dot(&x[j..], &y[j..])
    }

    pub unsafe fn dot3(x: &[f32], y: &[f32], z: &[f32]) -> f32 {
        let n = x.len();
        let mut acc = _mm256_setzero_ps();
        let mut j = 0;
        while j + 8 <= n {
            acc = _mm256_fmadd_ps(_mm256_mul_ps(load(x, j), load(y, j)), load(z, j), acc);
            j += 8;
        }
        horizontal_sum(acc) + super::portable::dot3(&x[j..], &y[j..], &z[j..])
    }

    /// `[coeff * e^0, ..., coeff * e^7]` as broadcast vectors, and `e^8`.
    #[inline(always)]
    unsafe fn taps(coeff: f32, e: f32) -> ([__m256; 8], __m256) {
        let mut out = [_mm256_setzero_ps(); 8];
        let mut power = coeff;
        for tap in out.iter_mut() {
            *tap = _mm256_set1_ps(power);
            power *= e;
        }
        (out, _mm256_set1_ps(e.powi(8)))
    }

    pub unsafe fn scan_forward(src: &[f32], coeff: f32, e: f32, out: &mut [f32]) {
        let n = src.len();
        let head = n.min(8);
        super::portable::scan_forward(&src[..head], coeff, e, &mut out[..head]);
        let (tap, e_block) = taps(coeff, e);
        let mut j = 8;
        while j + 8 <= n {
            // sum over t of coeff * e^t * src[j + k - t], for the eight cells k.
            let mut acc = _mm256_mul_ps(tap[0], load(src, j));
            for (t, &weight) in tap.iter().enumerate().skip(1) {
                acc = _mm256_fmadd_ps(weight, load(src, j - t), acc);
            }
            let value = _mm256_fmadd_ps(e_block, load(out, j - 8), acc);
            store(out, j, value);
            j += 8;
        }
        let start = j.max(head);
        for k in start..n {
            out[k] = coeff * src[k] + e * out[k - 1];
        }
    }

    pub unsafe fn scan_backward(src: &[f32], coeff: f32, e: f32, out: &mut [f32]) {
        let n = src.len();
        let tail = n.min(8);
        super::portable::scan_backward(&src[n - tail..], coeff, e, &mut out[n - tail..]);
        if n < 16 {
            for k in (0..n - tail).rev() {
                out[k] = coeff * src[k] + e * out[k + 1];
            }
            return;
        }
        let (tap, e_block) = taps(coeff, e);
        // Blocks [j, j + 8) from the right; out[j + 8 ..] is final.
        let mut j = n - 16;
        loop {
            let mut acc = _mm256_mul_ps(tap[0], load(src, j));
            for (t, &weight) in tap.iter().enumerate().skip(1) {
                acc = _mm256_fmadd_ps(weight, load(src, j + t), acc);
            }
            let value = _mm256_fmadd_ps(e_block, load(out, j + 8), acc);
            store(out, j, value);
            if j < 8 {
                break;
            }
            j -= 8;
        }
        for k in (0..j).rev() {
            out[k] = coeff * src[k] + e * out[k + 1];
        }
    }

    /// Eight-lane `exp`, same approximation as `portable::exp`.
    #[inline(always)]
    unsafe fn exp8(x: __m256) -> __m256 {
        let c = [
            std::f32::consts::LN_2,
            0.240_226_5,
            0.055_504_1,
            0.009_618_1,
            0.001_333_4,
        ];
        let clamped = _mm256_min_ps(
            _mm256_max_ps(x, _mm256_set1_ps(-40.0)),
            _mm256_set1_ps(40.0),
        );
        let t = _mm256_mul_ps(clamped, _mm256_set1_ps(std::f32::consts::LOG2_E));
        let k = _mm256_floor_ps(t);
        let f = _mm256_sub_ps(t, k);
        let mut poly = _mm256_set1_ps(c[4]);
        for &coefficient in c[..4].iter().rev() {
            poly = _mm256_fmadd_ps(poly, f, _mm256_set1_ps(coefficient));
        }
        poly = _mm256_fmadd_ps(poly, f, _mm256_set1_ps(1.0));
        let power = _mm256_slli_epi32::<23>(_mm256_add_epi32(
            _mm256_cvtps_epi32(k),
            _mm256_set1_epi32(127),
        ));
        _mm256_mul_ps(poly, _mm256_castsi256_ps(power))
    }

    pub unsafe fn gelu_in_place(x: &mut [f32]) {
        let n = x.len();
        let sign_mask = _mm256_set1_ps(-0.0);
        let one = _mm256_set1_ps(1.0);
        let c = [
            0.254_829_6f32,
            -0.284_496_74,
            1.421_413_7,
            -1.453_152,
            1.061_405_4,
        ];
        let mut j = 0;
        while j + 8 <= n {
            let v = load(x, j);
            let z = _mm256_mul_ps(
                _mm256_andnot_ps(sign_mask, v),
                _mm256_set1_ps(std::f32::consts::FRAC_1_SQRT_2),
            );
            let t = _mm256_div_ps(one, _mm256_fmadd_ps(_mm256_set1_ps(0.327_591_1), z, one));
            let mut poly = _mm256_set1_ps(c[4]);
            for &coefficient in c[..4].iter().rev() {
                poly = _mm256_fmadd_ps(poly, t, _mm256_set1_ps(coefficient));
            }
            poly = _mm256_mul_ps(poly, t);
            let tail = exp8(_mm256_xor_ps(_mm256_mul_ps(z, z), sign_mask));
            let erf = _mm256_fnmadd_ps(poly, tail, one);
            let signed = _mm256_or_ps(erf, _mm256_and_ps(v, sign_mask));
            let value = _mm256_mul_ps(
                _mm256_mul_ps(_mm256_set1_ps(0.5), v),
                _mm256_add_ps(one, signed),
            );
            store(x, j, value);
            j += 8;
        }
        for value in x[j..].iter_mut() {
            *value = super::portable::gelu(*value);
        }
    }

    /// The 6 x 16 output tile of `matmul_packed`: twelve accumulators, two
    /// weight vectors and one broadcast per input column.
    pub unsafe fn tile_6x16(a: *const f32, w: *const f32, k_len: usize) -> [[f32; 16]; 6] {
        let mut c00 = _mm256_setzero_ps();
        let mut c01 = _mm256_setzero_ps();
        let mut c10 = _mm256_setzero_ps();
        let mut c11 = _mm256_setzero_ps();
        let mut c20 = _mm256_setzero_ps();
        let mut c21 = _mm256_setzero_ps();
        let mut c30 = _mm256_setzero_ps();
        let mut c31 = _mm256_setzero_ps();
        let mut c40 = _mm256_setzero_ps();
        let mut c41 = _mm256_setzero_ps();
        let mut c50 = _mm256_setzero_ps();
        let mut c51 = _mm256_setzero_ps();
        for k in 0..k_len {
            let w0 = _mm256_loadu_ps(w.add(k * 16));
            let w1 = _mm256_loadu_ps(w.add(k * 16 + 8));
            let ap = a.add(k * 6);
            let a0 = _mm256_broadcast_ss(&*ap);
            c00 = _mm256_fmadd_ps(a0, w0, c00);
            c01 = _mm256_fmadd_ps(a0, w1, c01);
            let a1 = _mm256_broadcast_ss(&*ap.add(1));
            c10 = _mm256_fmadd_ps(a1, w0, c10);
            c11 = _mm256_fmadd_ps(a1, w1, c11);
            let a2 = _mm256_broadcast_ss(&*ap.add(2));
            c20 = _mm256_fmadd_ps(a2, w0, c20);
            c21 = _mm256_fmadd_ps(a2, w1, c21);
            let a3 = _mm256_broadcast_ss(&*ap.add(3));
            c30 = _mm256_fmadd_ps(a3, w0, c30);
            c31 = _mm256_fmadd_ps(a3, w1, c31);
            let a4 = _mm256_broadcast_ss(&*ap.add(4));
            c40 = _mm256_fmadd_ps(a4, w0, c40);
            c41 = _mm256_fmadd_ps(a4, w1, c41);
            let a5 = _mm256_broadcast_ss(&*ap.add(5));
            c50 = _mm256_fmadd_ps(a5, w0, c50);
            c51 = _mm256_fmadd_ps(a5, w1, c51);
        }
        let mut tile = [[0.0f32; 16]; 6];
        let rows = [
            (c00, c01),
            (c10, c11),
            (c20, c21),
            (c30, c31),
            (c40, c41),
            (c50, c51),
        ];
        for (target, (low, high)) in tile.iter_mut().zip(rows) {
            _mm256_storeu_ps(target.as_mut_ptr(), low);
            _mm256_storeu_ps(target.as_mut_ptr().add(8), high);
        }
        tile
    }

    /// Dot products of `w` with columns `at..at + w.len()` of `count` (at most
    /// eight) rows of `block`, which are `stride` values long.
    pub unsafe fn dot_rows(
        block: &[f32],
        stride: usize,
        at: usize,
        count: usize,
        w: &[f32],
    ) -> [f32; 8] {
        let n = w.len();
        // Rows beyond `count` read `w` itself; their results are discarded.
        let row = |k: usize| {
            if k < count {
                block.as_ptr().add(k * stride + at)
            } else {
                w.as_ptr()
            }
        };
        let (p0, p1, p2, p3) = (row(0), row(1), row(2), row(3));
        let (p4, p5, p6, p7) = (row(4), row(5), row(6), row(7));
        let wp = w.as_ptr();
        // Eight named accumulators, so that each stays in its own register.
        let mut a0 = _mm256_setzero_ps();
        let mut a1 = _mm256_setzero_ps();
        let mut a2 = _mm256_setzero_ps();
        let mut a3 = _mm256_setzero_ps();
        let mut a4 = _mm256_setzero_ps();
        let mut a5 = _mm256_setzero_ps();
        let mut a6 = _mm256_setzero_ps();
        let mut a7 = _mm256_setzero_ps();
        let mut j = 0;
        while j + 8 <= n {
            let wv = _mm256_loadu_ps(wp.add(j));
            a0 = _mm256_fmadd_ps(_mm256_loadu_ps(p0.add(j)), wv, a0);
            a1 = _mm256_fmadd_ps(_mm256_loadu_ps(p1.add(j)), wv, a1);
            a2 = _mm256_fmadd_ps(_mm256_loadu_ps(p2.add(j)), wv, a2);
            a3 = _mm256_fmadd_ps(_mm256_loadu_ps(p3.add(j)), wv, a3);
            a4 = _mm256_fmadd_ps(_mm256_loadu_ps(p4.add(j)), wv, a4);
            a5 = _mm256_fmadd_ps(_mm256_loadu_ps(p5.add(j)), wv, a5);
            a6 = _mm256_fmadd_ps(_mm256_loadu_ps(p6.add(j)), wv, a6);
            a7 = _mm256_fmadd_ps(_mm256_loadu_ps(p7.add(j)), wv, a7);
            j += 8;
        }
        let acc = [a0, a1, a2, a3, a4, a5, a6, a7];
        let p = [p0, p1, p2, p3, p4, p5, p6, p7];
        let mut out = [0.0f32; 8];
        for k in 0..count {
            let mut total = horizontal_sum(acc[k]);
            for (t, &weight) in w.iter().enumerate().skip(j) {
                total += *p[k].add(t) * weight;
            }
            out[k] = total;
        }
        out
    }

    pub unsafe fn exp_in_place(x: &mut [f32]) {
        let n = x.len();
        let mut j = 0;
        while j + 8 <= n {
            let value = exp8(load(x, j));
            store(x, j, value);
            j += 8;
        }
        for value in x[j..].iter_mut() {
            *value = super::portable::exp(*value);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f32 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 40) as f32) / (1u64 << 24) as f32
        }
        fn vec(&mut self, n: usize) -> Vec<f32> {
            (0..n).map(|_| self.next()).collect()
        }
    }

    fn close(a: &[f32], b: &[f32]) {
        assert_eq!(a.len(), b.len());
        for (j, (p, q)) in a.iter().zip(b).enumerate() {
            assert!(
                (p - q).abs() <= 2e-4 * q.abs().max(1.0),
                "index {j}: {p} vs {q}"
            );
        }
    }

    #[test]
    fn kernels_match_portable_versions() {
        let mut rng = Lcg(5);
        for n in [0usize, 1, 7, 8, 9, 15, 16, 17, 23, 24, 33, 64, 101] {
            let (e, x, y, z, w) = (rng.vec(n), rng.vec(n), rng.vec(n), rng.vec(n), rng.vec(n));
            let (a, b, c, d) = (rng.next(), rng.next(), rng.next(), rng.next());
            let (mut got, mut want) = (vec![0.0; n], vec![0.0; n]);

            lin4_mul(&mut got, &e, a, &x, b, &y, c, &z, d, &w);
            portable::lin4_mul(&mut want, &e, a, &x, b, &y, c, &z, d, &w);
            close(&got, &want);

            lin4(&mut got, a, &x, b, &y, c, &z, d, &w);
            portable::lin4(&mut want, a, &x, b, &y, c, &z, d, &w);
            close(&got, &want);

            lin2_add(&mut got, a, &x, b, &y, &z);
            portable::lin2_add(&mut want, a, &x, b, &y, &z);
            close(&got, &want);

            lin2(&mut got, a, &x, b, &y);
            portable::lin2(&mut want, a, &x, b, &y);
            close(&got, &want);

            mul_scaled(&mut got, &x, &y, a);
            portable::mul_scaled(&mut want, &x, &y, a);
            close(&got, &want);

            got.copy_from_slice(&z);
            want.copy_from_slice(&z);
            axpy(&mut got, a, &x);
            portable::axpy(&mut want, a, &x);
            close(&got, &want);

            got.copy_from_slice(&e);
            want.copy_from_slice(&e);
            axpy4(&mut got, [a, b, c, d], &x, &y, &z, &w);
            portable::axpy4(&mut want, [a, b, c, d], &x, &y, &z, &w);
            close(&got, &want);

            close(&[sum3(&x, &y, &z)], &[portable::sum3(&x, &y, &z)]);
            close(
                &[weighted_max_sum(&x, &y, &z)],
                &[portable::weighted_max_sum(&x, &y, &z)],
            );
            close(&[dot(&x, &y)], &[portable::dot(&x, &y)]);
            close(&[dot3(&x, &y, &z)], &[portable::dot3(&x, &y, &z)]);

            let ext = 0.2 + 0.79 * rng.next();
            scan_forward(&x, a, ext, &mut got);
            portable::scan_forward(&x, a, ext, &mut want);
            close(&got, &want);
            scan_backward(&x, a, ext, &mut got);
            portable::scan_backward(&x, a, ext, &mut want);
            close(&got, &want);

            let mut logits: Vec<f32> = x.iter().map(|v| 30.0 * (v - 0.5)).collect();
            let expected: Vec<f32> = logits.iter().map(|v| v.exp()).collect();
            exp_in_place(&mut logits);
            close(&logits, &expected);
        }
    }

    #[test]
    fn matmul_and_gelu_match_reference() {
        let mut rng = Lcg(9);
        for (rows, n_in, n_out) in [
            (1usize, 5usize, 3usize),
            (9, 24, 7),
            (40, 37, 11),
            (33, 64, 5),
        ] {
            let a = rng.vec(rows * n_in);
            let w = rng.vec(n_out * n_in);
            let bias = rng.vec(n_out);
            let mut got = vec![0.0f32; rows * n_out];
            matmul_bt(&a, &w, &bias, n_in, n_out, &mut got);
            let mut want = vec![0.0f32; rows * n_out];
            for r in 0..rows {
                for j in 0..n_out {
                    want[r * n_out + j] = bias[j]
                        + (0..n_in)
                            .map(|k| a[r * n_in + k] * w[j * n_in + k])
                            .sum::<f32>();
                }
            }
            close(&got, &want);
            let mut data = vec![0.0f32; packed_len(n_in, n_out)];
            pack_weights(&w, n_in, n_out, &mut data);
            got.iter_mut().for_each(|v| *v = -1.0);
            matmul_packed(
                &a,
                PackedWeights {
                    n_in,
                    n_out,
                    data: &data,
                },
                &bias,
                &mut got,
            );
            close(&got, &want);
        }
        // A wide case that crosses the column-block and super-block limits.
        let (rows, n_in, n_out) = (13usize, 1000usize, 150usize);
        let (a, w, bias) = (rng.vec(rows * n_in), rng.vec(n_out * n_in), rng.vec(n_out));
        let (mut got, mut want) = (vec![0.0f32; rows * n_out], vec![0.0f32; rows * n_out]);
        matmul_bt(&a, &w, &bias, n_in, n_out, &mut want);
        let mut data = vec![0.0f32; packed_len(n_in, n_out)];
        pack_weights(&w, n_in, n_out, &mut data);
        matmul_packed(
            &a,
            PackedWeights {
                n_in,
                n_out,
                data: &data,
            },
            &bias,
            &mut got,
        );
        close(&got, &want);
        let mut values: Vec<f32> = (0..203).map(|k| (k as f32 - 100.0) * 0.07).collect();
        // Reference values of the exact GELU from the error function.
        let exact = |x: f32| {
            let z = (x as f64) / std::f64::consts::SQRT_2;
            // erf by numerical integration of exp(-t^2), enough for a test.
            let steps = 2000;
            let h = z / steps as f64;
            let integral: f64 = (0..steps)
                .map(|k| (-((k as f64 + 0.5) * h).powi(2)).exp() * h)
                .sum();
            (0.5 * x as f64 * (1.0 + 2.0 / std::f64::consts::PI.sqrt() * integral)) as f32
        };
        let want: Vec<f32> = values.iter().map(|&v| exact(v)).collect();
        gelu_in_place(&mut values);
        for (got, want) in values.iter().zip(&want) {
            assert!((got - want).abs() < 2e-4, "gelu: {got} vs {want}");
        }
    }

    #[test]
    fn blocks_above_threshold_are_visited() {
        let mut x = vec![0.1f32; 37];
        let y = vec![1.0f32; 37];
        x[3] = 0.9;
        x[20] = 0.8;
        x[36] = 0.7;
        let mut seen = Vec::new();
        for_blocks_above(&x, &y, 0.5, |start, end| seen.push((start, end)));
        assert_eq!(seen, vec![(0, 8), (16, 24), (32, 37)]);
    }
}
