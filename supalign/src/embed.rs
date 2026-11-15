//! Residue embeddings from a learned encoder, and emission odds from them.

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

impl Embeddings {
    /// Read a file written by `ml/export_emb.py`.
    pub fn read(path: &Path) -> io::Result<Self> {
        let bytes = fs::read(path)?;
        let bad = |what: &str| {
            io::Error::new(io::ErrorKind::InvalidData, format!("{}: {what}", path.display()))
        };
        if bytes.len() < 24 || &bytes[..8] != MAGIC {
            return Err(bad("not an embedding file"));
        }
        let u32_at = |at: usize| u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
        let f32_at = |at: usize| f32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
        let (n_seq, dim) = (u32_at(8) as usize, u32_at(12) as usize);
        let (scale, null) = (f32_at(16), f32_at(20));
        let mut at = 24;
        let mut vectors: Vec<Vec<f32>> = Vec::with_capacity(n_seq);
        for _ in 0..n_seq {
            if at + 4 > bytes.len() {
                return Err(bad("truncated"));
            }
            let len = u32_at(at) as usize;
            at += 4;
            let end = at + len * dim * 2;
            if end > bytes.len() {
                return Err(bad("truncated"));
            }
            vectors.push(
                bytes[at..end]
                    .chunks_exact(2)
                    .map(|pair| half_to_f32(u16::from_le_bytes([pair[0], pair[1]])))
                    .collect(),
            );
            at = end;
        }
        let transposed: Vec<Vec<f32>> = vectors.iter().map(|v| transpose(v, dim)).collect();
        Ok(Self { dim, scale, null, vectors, transposed })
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
            // One scaled column of y per embedding dimension: plain axpy loops.
            for (&coefficient, column) in a.iter().zip(vy_t.chunks_exact(len_y)) {
                let c = slope * coefficient;
                for (slot, &v) in row.iter_mut().zip(column) {
                    *slot = c.mul_add(v, *slot);
                }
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

/// `exp(x)` with a relative error below 2e-4, written so that loops over it vectorise.
#[inline(always)]
pub fn fast_exp(x: f32) -> f32 {
    let t = x.clamp(-40.0, 40.0) * std::f32::consts::LOG2_E;
    let k = t.floor();
    let f = t - k;
    let poly = 1.0
        + f * (0.693_147_2
            + f * (0.240_226_5 + f * (0.055_504_1 + f * (0.009_618_1 + f * 0.001_333_4))));
    poly * f32::from_bits(((k as i32 + 127) as u32) << 23)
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
    fn half_conversion_matches_known_values() {
        assert_eq!(half_to_f32(0x3c00), 1.0);
        assert_eq!(half_to_f32(0xc000), -2.0);
        assert_eq!(half_to_f32(0x3555), 0.333_251_95);
        assert_eq!(half_to_f32(0x0000), 0.0);
        assert_eq!(half_to_f32(0x0001), 5.960_464_5e-8);
        assert_eq!(half_to_f32(0x7c00), f32::INFINITY);
    }

    #[test]
    fn fast_exp_is_close_to_exp() {
        let mut x = -20.0f32;
        while x < 20.0 {
            let (got, want) = (fast_exp(x), x.exp());
            assert!(((got - want) / want).abs() < 2e-4, "exp({x}): {got} vs {want}");
            x += 0.0137;
        }
    }
}
