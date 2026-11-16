//! Amino-acid alphabet and substitution odds.

/// Number of residue classes: 20 amino acids plus one class for everything else.
pub const NSYM: usize = 21;
/// Index of the catch-all class (X, B, Z, U, O, J, ...).
pub const UNKNOWN: u8 = 20;

const ORDER: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";

/// BLOSUM62 in half-bit units, rows and columns in `ORDER`.
#[rustfmt::skip]
const BLOSUM62: [[i8; 20]; 20] = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
];

/// Half-bit score of the catch-all class against anything.
const UNKNOWN_SCORE: f32 = -1.0;

/// Map residue letters to class indices (case-insensitive).
pub fn encode(residues: &[u8]) -> Vec<u8> {
    let mut table = [UNKNOWN; 256];
    for (index, &letter) in ORDER.iter().enumerate() {
        table[letter as usize] = index as u8;
        table[letter.to_ascii_lowercase() as usize] = index as u8;
    }
    residues.iter().map(|&b| table[b as usize]).collect()
}

/// Emission odds `2^(score / (2 * temperature))` for every pair of classes.
pub fn blosum62_odds(temperature: f32) -> [[f32; NSYM]; NSYM] {
    let mut odds = [[0.0f32; NSYM]; NSYM];
    for a in 0..NSYM {
        for b in 0..NSYM {
            let score = if a < 20 && b < 20 {
                BLOSUM62[a][b] as f32
            } else {
                UNKNOWN_SCORE
            };
            odds[a][b] = (score * std::f32::consts::LN_2 / (2.0 * temperature)).exp();
        }
    }
    odds
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blosum62_is_symmetric_with_known_entries() {
        for (a, row) in BLOSUM62.iter().enumerate() {
            for (b, &score) in row.iter().enumerate() {
                assert_eq!(score, BLOSUM62[b][a], "asymmetric at {a},{b}");
            }
        }
        let code = |c: u8| encode(&[c])[0] as usize;
        assert_eq!(BLOSUM62[code(b'W')][code(b'W')], 11);
        assert_eq!(BLOSUM62[code(b'C')][code(b'C')], 9);
        assert_eq!(BLOSUM62[code(b'I')][code(b'V')], 3);
        assert_eq!(BLOSUM62[code(b'F')][code(b'Y')], 3);
        assert_eq!(BLOSUM62[code(b'D')][code(b'L')], -4);
        // The row sums of the standard matrix, a transcription check.
        let sums: Vec<i32> = BLOSUM62
            .iter()
            .map(|row| row.iter().map(|&v| v as i32).sum())
            .collect();
        assert_eq!(sums.iter().sum::<i32>(), -426);
    }

    #[test]
    fn encode_maps_unknown_letters_to_catch_all() {
        assert_eq!(encode(b"aAxXbZ*"), vec![0, 0, 20, 20, 20, 20, 20]);
    }
}
