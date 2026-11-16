//! Residue embeddings from a learned encoder, and emission odds from them.

use crate::kernels;
use rayon::prelude::*;
use std::fs;
use std::io;
use std::path::Path;

/// Unit residue vectors of every sequence of one family.
pub struct Embeddings {
    pub dim: usize,
    /// Multiplier of the dot product.
    pub scale: f32,
    /// Logit of "no partner"; the log-odds of a match is `scale * dot - null`.
    pub null: f32,
    /// One row-major `length x dim` matrix per sequence.
    pub vectors: Vec<Vec<f32>>,
    /// The same matrices dimension-major (`dim x length`), for fast products.
    transposed: Vec<Vec<f32>>,
}

const MAGIC: &[u8; 8] = b"SEMB\x01\0\0\0";

/// Largest squared length accepted for a stored residue vector: one, with
/// room for half-precision rounding. A non-finite value fails the comparison.
const MAX_SQUARED_NORM: f32 = 1.02;

impl Embeddings {
    /// Wrap residue vectors (one row-major `length x dim` matrix per sequence).
    pub fn new(dim: usize, scale: f32, null: f32, vectors: Vec<Vec<f32>>) -> Self {
        let transposed: Vec<Vec<f32>> = vectors.par_iter().map(|v| transpose(v, dim)).collect();
        Self {
            dim,
            scale,
            null,
            vectors,
            transposed,
        }
    }

    /// The embeddings of the sequences `indices`, in that order.
    pub fn subset(&self, indices: &[usize]) -> Self {
        let vectors = indices.iter().map(|&i| self.vectors[i].clone()).collect();
        Self::new(self.dim, self.scale, self.null, vectors)
    }

    /// Write the vectors in the format that `read` accepts (float16 values).
    pub fn write(&self, path: &Path) -> io::Result<()> {
        let mut bytes = Vec::new();
        bytes.extend_from_slice(MAGIC);
        bytes.extend_from_slice(&(self.vectors.len() as u32).to_le_bytes());
        bytes.extend_from_slice(&(self.dim as u32).to_le_bytes());
        bytes.extend_from_slice(&self.scale.to_le_bytes());
        bytes.extend_from_slice(&self.null.to_le_bytes());
        for vector in &self.vectors {
            bytes.extend_from_slice(&((vector.len() / self.dim) as u32).to_le_bytes());
            for &value in vector {
                bytes.extend_from_slice(&f32_to_half(value).to_le_bytes());
            }
        }
        fs::write(path, bytes)
    }

    /// Read a file written by `ml/export_emb.py`.
    pub fn read(path: &Path) -> io::Result<Self> {
        let bytes = fs::read(path)?;
        let bad = |what: &str| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{}: {what}", path.display()),
            )
        };
        if bytes.len() < 24 || &bytes[..8] != MAGIC {
            return Err(bad("not an embedding file"));
        }
        let u32_at = |at: usize| u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
        let f32_at = |at: usize| f32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
        let (n_seq, dim) = (u32_at(8) as usize, u32_at(12) as usize);
        let (scale, null) = (f32_at(16), f32_at(20));
        if dim == 0 || !scale.is_finite() || !null.is_finite() {
            return Err(bad("invalid dimension or scale in the header"));
        }
        // Find the byte range of every sequence first, then decode in parallel:
        // a family of 1,000 sequences holds tens of millions of values.
        let mut at = 24;
        let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(n_seq.min(1 << 20));
        for _ in 0..n_seq {
            if at + 4 > bytes.len() {
                return Err(bad("truncated"));
            }
            let len = u32_at(at) as usize;
            at += 4;
            let end = len
                .checked_mul(dim * 2)
                .and_then(|size| size.checked_add(at))
                .filter(|&end| end <= bytes.len())
                .ok_or_else(|| bad("truncated"))?;
            ranges.push((at, end));
            at = end;
        }
        if at != bytes.len() {
            return Err(bad("extra bytes after the last sequence"));
        }
        let vectors: Vec<Vec<f32>> = ranges
            .par_iter()
            .map(|&(start, end)| {
                bytes[start..end]
                    .chunks_exact(2)
                    .map(|pair| half_to_f32(u16::from_le_bytes([pair[0], pair[1]])))
                    .collect()
            })
            .collect();
        // Residue vectors are unit vectors, so a dot product of two of them is
        // at most one. The pair model relies on that bound.
        let unit = |vector: &Vec<f32>| {
            vector
                .chunks_exact(dim)
                .all(|v| kernels::dot(v, v) <= MAX_SQUARED_NORM)
        };
        if !vectors.par_iter().all(unit) {
            return Err(bad("a residue vector is not a unit vector"));
        }
        Ok(Self::new(dim, scale, null, vectors))
    }

    /// Largest absolute match logit that `logits` can return for these
    /// settings: `|shift - gain * null| + |gain * scale|` times the largest dot
    /// product of two stored vectors.
    pub fn logit_bound(&self, gain: f32, shift: f32) -> f32 {
        (shift - gain * self.null).abs() + (gain * self.scale).abs() * MAX_SQUARED_NORM
    }

    /// Number of residues of sequence `index`.
    pub fn len_of(&self, index: usize) -> usize {
        self.vectors[index].len() / self.dim
    }

    /// Fill `out` (row-major `len_x x len_y`) with the match logits of a pair:
    /// `gain * (scale * dot - null) + shift`.
    pub fn logits(&self, x: usize, y: usize, gain: f32, shift: f32, out: &mut [f32]) {
        let dim = self.dim;
        let (vx, vy_t) = (&self.vectors[x], &self.transposed[y]);
        let len_y = vy_t.len() / dim;
        let slope = gain * self.scale;
        let offset = shift - gain * self.null;
        for (row, a) in out.chunks_exact_mut(len_y).zip(vx.chunks_exact(dim)) {
            row.iter_mut().for_each(|v| *v = offset);
            // One scaled column of y per embedding dimension, four at a time.
            let mut coefficients = a.chunks_exact(4);
            let mut columns = vy_t.chunks_exact(4 * len_y);
            for (c, block) in (&mut coefficients).zip(&mut columns) {
                let (x0, rest) = block.split_at(len_y);
                let (x1, rest) = rest.split_at(len_y);
                let (x2, x3) = rest.split_at(len_y);
                let scaled = [slope * c[0], slope * c[1], slope * c[2], slope * c[3]];
                kernels::axpy4(row, scaled, x0, x1, x2, x3);
            }
            let tail = columns.remainder().chunks_exact(len_y);
            for (&coefficient, column) in coefficients.remainder().iter().zip(tail) {
                kernels::axpy(row, slope * coefficient, column);
            }
        }
    }
}

fn transpose(matrix: &[f32], dim: usize) -> Vec<f32> {
    let len = matrix.len() / dim;
    let mut out = vec![0.0f32; matrix.len()];
    for (i, row) in matrix.chunks_exact(dim).enumerate() {
        for (d, &value) in row.iter().enumerate() {
            out[d * len + i] = value;
        }
    }
    out
}

/// Convert a single-precision value in the normal half range to half
/// precision, rounding to nearest (values here are components of unit vectors).
fn f32_to_half(value: f32) -> u16 {
    let bits = value.to_bits();
    let sign = ((bits >> 16) & 0x8000) as u16;
    let exponent = ((bits >> 23) & 0xff) as i32 - 127 + 15;
    let fraction = bits & 0x007f_ffff;
    if exponent <= 0 {
        // Below the half normal range: flush to signed zero (|value| < 6.1e-5).
        return sign;
    }
    if exponent >= 31 {
        return sign | 0x7c00;
    }
    let mut half = ((exponent as u32) << 10) | (fraction >> 13);
    if fraction & 0x1000 != 0 {
        half += 1;
    }
    sign | half as u16
}

/// Convert an IEEE half-precision value to single precision.
fn half_to_f32(half: u16) -> f32 {
    let sign = ((half >> 15) as u32) << 31;
    let exponent = ((half >> 10) & 0x1f) as u32;
    let fraction = (half & 0x3ff) as u32;
    let bits = match exponent {
        0 if fraction == 0 => sign,
        0 => {
            // Subnormal: normalise the fraction.
            let shift = fraction.leading_zeros() - 21;
            let fraction = (fraction << shift) & 0x3ff;
            sign | ((113 - shift) << 23) | (fraction << 13)
        }
        31 => sign | 0x7f80_0000 | (fraction << 13),
        _ => sign | ((exponent + 112) << 23) | (fraction << 13),
    };
    f32::from_bits(bits)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn logits_are_scaled_dot_products() {
        let dim = 3;
        let vx = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let vy = vec![0.5, 0.5, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0];
        let emb = Embeddings {
            dim,
            scale: 2.0,
            null: 1.0,
            transposed: vec![transpose(&vx, dim), transpose(&vy, dim)],
            vectors: vec![vx, vy],
        };
        let mut out = vec![0.0f32; 6];
        emb.logits(0, 1, 1.0, 0.25, &mut out);
        assert_eq!(out, vec![0.25, -0.75, 1.25, 0.25, -0.75, -0.75]);
    }

    #[test]
    fn half_round_trip_is_close() {
        for &value in &[0.0f32, 1.0, -1.0, 0.333, -0.0721, 0.999_9, 1e-3] {
            let back = half_to_f32(f32_to_half(value));
            assert!(
                (back - value).abs() <= 6e-4 * value.abs().max(0.1),
                "{value} -> {back}"
            );
        }
    }

    /// A file is read back when its vectors are unit vectors and refused when
    /// one of them is longer or holds an infinite value.
    #[test]
    fn read_accepts_unit_vectors_only() {
        let dir = std::env::temp_dir().join(format!("supalign-semb-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("pair.semb");
        let write = |vectors: Vec<Vec<f32>>| {
            Embeddings::new(2, 12.0, 2.5, vectors).write(&path).unwrap();
            Embeddings::read(&path)
        };
        let unit = vec![vec![0.6, 0.8, 1.0, 0.0], vec![0.0, -1.0]];
        let read = write(unit).unwrap();
        assert_eq!((read.len_of(0), read.len_of(1)), (2, 1));
        assert!(read.logit_bound(0.5, -1.0) < 9.0);
        assert!(write(vec![vec![0.6, 0.8, 1.0, 0.5]]).is_err());
        assert!(write(vec![vec![f32::INFINITY, 0.0]]).is_err());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn half_conversion_matches_known_values() {
        assert_eq!(half_to_f32(0x3c00), 1.0);
        assert_eq!(half_to_f32(0xc000), -2.0);
        assert_eq!(half_to_f32(0x3555), 0.333_251_95);
        assert_eq!(half_to_f32(0x0000), 0.0);
        assert_eq!(half_to_f32(0x0001), 5.960_464_5e-8);
        assert_eq!(half_to_f32(0x7c00), f32::INFINITY);
    }
}
