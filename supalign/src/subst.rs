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

/// Gonnet PAM 250 (Gonnet, Cohen and Benner 1992) in tenths of its unit,
/// `10 * log10(odds)`; rows and columns in `ORDER`.
#[rustfmt::skip]
const GONNET250: [[i16; 20]; 20] = [
    [  24,  -6,  -3,  -3,   5,  -2,   0,   5,  -8,  -8, -12,  -4,  -7, -23,   3,  11,   6, -36, -22,   1],
    [  -6,  47,   3,  -3, -22,  15,   4, -10,   6, -24, -22,  27, -17, -32,  -9,  -2,  -2, -16, -18, -20],
    [  -3,   3,  38,  22, -18,   7,   9,   4,  12, -28, -30,   8, -22, -31,  -9,   9,   5, -36, -14, -22],
    [  -3,  -3,  22,  47, -32,   9,  27,   1,   4, -38, -40,   5, -30, -45,  -7,   5,   0, -52, -28, -29],
    [   5, -22, -18, -32, 115, -24, -30, -20, -13, -11, -15, -28,  -9,  -8, -31,   1,  -5, -10,  -5,   0],
    [  -2,  15,   7,   9, -24,  27,  17, -10,  12, -19, -16,  15, -10, -26,  -2,   2,   0, -27, -17, -15],
    [   0,   4,   9,  27, -30,  17,  36,  -8,   4, -27, -28,  12, -20, -39,  -5,   2,  -1, -43, -27, -19],
    [   5, -10,   4,   1, -20, -10,  -8,  66, -14, -45, -44, -11, -35, -52, -16,   4, -11, -40, -40, -33],
    [  -8,   6,  12,   4, -13,  12,   4, -14,  60, -22, -19,   6, -13,  -1, -11,  -2,  -3,  -8,  22, -20],
    [  -8, -24, -28, -38, -11, -19, -27, -45, -22,  40,  28, -21,  25,  10, -26, -18,  -6, -18,  -7,  31],
    [ -12, -22, -30, -40, -15, -16, -28, -44, -19,  28,  40, -21,  28,  20, -23, -21, -13,  -7,   0,  18],
    [  -4,  27,   8,   5, -28,  15,  12, -11,   6, -21, -21,  32, -14, -33,  -6,   1,   1, -35, -21, -17],
    [  -7, -17, -22, -30,  -9, -10, -20, -35, -13,  25,  28, -14,  43,  16, -24, -14,  -6, -10,  -2,  16],
    [ -23, -32, -31, -45,  -8, -26, -39, -52,  -1,  10,  20, -33,  16,  70, -38, -28, -22,  36,  51,   1],
    [   3,  -9,  -9,  -7, -31,  -2,  -5, -16, -11, -26, -23,  -6, -24, -38,  76,   4,   1, -50, -31, -18],
    [  11,  -2,   9,   5,   1,   2,   2,   4,  -2, -18, -21,   1, -14, -28,   4,  22,  15, -33, -19, -10],
    [   6,  -2,   5,   0,  -5,   0,  -1, -11,  -3,  -6, -13,   1,  -6, -22,   1,  15,  25, -35, -19,   0],
    [ -36, -16, -36, -52, -10, -27, -43, -40,  -8, -18,  -7, -35, -10,  36, -50, -33, -35, 142,  41, -26],
    [ -22, -18, -14, -28,  -5, -17, -27, -40,  22,  -7,   0, -21,  -2,  51, -31, -19, -19,  41,  78, -11],
    [   1, -20, -22, -29,   0, -15, -19, -33, -20,  31,  18, -17,  16,   1, -18, -10,   0, -26, -11,  34],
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

/// Emission odds of the Gonnet PAM 250 matrix, `10^(score / (10 * temperature))`;
/// the catch-all class has odds one.
pub fn gonnet250_odds(temperature: f32) -> [[f32; NSYM]; NSYM] {
    let mut odds = [[1.0f32; NSYM]; NSYM];
    for a in 0..20 {
        for b in 0..20 {
            let score = GONNET250[a][b] as f32 / 10.0;
            odds[a][b] = (score * std::f32::consts::LN_10 / (10.0 * temperature)).exp();
        }
    }
    odds
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gonnet250_is_symmetric_with_known_entries() {
        for (a, row) in GONNET250.iter().enumerate() {
            for (b, &score) in row.iter().enumerate() {
                assert_eq!(score, GONNET250[b][a], "asymmetric at {a},{b}");
            }
        }
        let code = |c: u8| encode(&[c])[0] as usize;
        assert_eq!(GONNET250[code(b'W')][code(b'W')], 142);
        assert_eq!(GONNET250[code(b'C')][code(b'C')], 115);
        assert_eq!(GONNET250[code(b'I')][code(b'V')], 31);
        assert_eq!(GONNET250[code(b'D')][code(b'L')], -40);
        // Sums of the published matrix, a transcription check.
        let total: i32 = GONNET250.iter().flatten().map(|&v| v as i32).sum();
        let diagonal: i32 = (0..20).map(|a| GONNET250[a][a] as i32).sum();
        assert_eq!((total, diagonal), (-2738, 1062));
        // Odds: 10^(score / 10) at temperature one, one for the catch-all class.
        let odds = gonnet250_odds(1.0);
        let ww = odds[code(b'W')][code(b'W')];
        assert!((ww - 10f32.powf(1.42)).abs() < 1e-3);
        assert_eq!(odds[UNKNOWN as usize][code(b'W')], 1.0);
        let cooler = gonnet250_odds(2.0)[code(b'W')][code(b'W')];
        assert!((cooler - 10f32.powf(0.71)).abs() < 1e-3);
    }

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
