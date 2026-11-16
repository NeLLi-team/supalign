//! Pairwise calibration benchmark: score posteriors against reference pairs.
//!
//! Input is a FASTA file with two sequences per pair and a reference file with
//! one line per pair: three tab-separated, comma-separated lists (residue
//! indices `i`, residue indices `j`, and 0/1 flags for pairs within 5 A).

use crate::embed::Embeddings;
use crate::fasta::Record;
use crate::pairhmm::Workspace;
use crate::params::Params;
use crate::pipeline::Scorer;
use crate::progressive::{align_to_columns, MergeSettings};
use crate::subst::encode;
use rayon::prelude::*;
use std::fs;
use std::io;
use std::path::Path;

/// Reference alignment of one pair.
pub struct PairRef {
    pub i: Vec<u32>,
    pub j: Vec<u32>,
    pub close: Vec<bool>,
}

/// Read the reference file.
pub fn read_refs(path: &Path) -> io::Result<Vec<PairRef>> {
    let parse = |field: &str| -> Vec<u32> {
        field
            .split(',')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse().unwrap_or(0))
            .collect()
    };
    Ok(fs::read_to_string(path)?
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let mut fields = line.split('\t');
            let i = parse(fields.next().unwrap_or(""));
            let j = parse(fields.next().unwrap_or(""));
            let close = parse(fields.next().unwrap_or(""))
                .iter()
                .map(|&v| v != 0)
                .collect();
            PairRef { i, j, close }
        })
        .collect())
}

/// Sums over all pairs; see `Totals::report`.
#[derive(Default, Clone, Copy)]
struct Totals {
    log_match: f64,
    n_match: f64,
    log_null: f64,
    n_null: f64,
    true_positive: f64,
    predicted: f64,
    reference: f64,
    squared: f64,
    true_mass: f64,
}

impl Totals {
    fn add(self, other: Totals) -> Totals {
        Totals {
            log_match: self.log_match + other.log_match,
            n_match: self.n_match + other.n_match,
            log_null: self.log_null + other.log_null,
            n_null: self.n_null + other.n_null,
            true_positive: self.true_positive + other.true_positive,
            predicted: self.predicted + other.predicted,
            reference: self.reference + other.reference,
            squared: self.squared + other.squared,
            true_mass: self.true_mass + other.true_mass,
        }
    }
}

/// Smallest probability counted in the log loss.
const FLOOR: f64 = 1e-4;

/// Run the benchmark and return one line of `name=value` metrics:
/// `brier` (squared error of the posterior over all residue pairs, divided by
/// the number of reference pairs within 5 A),
/// `logloss` (mean negative log probability of the reference state of each
/// residue: its partner if aligned within 5 A, "no partner" if unaligned),
/// and precision, recall and F1 of the maximum-expected-accuracy alignment
/// that keeps pairs above `min_support`.
pub fn run(
    records: &[Record],
    embeddings: Option<&Embeddings>,
    refs: &[PairRef],
    params: &Params,
) -> String {
    assert_eq!(
        records.len(),
        2 * refs.len(),
        "need two sequences per reference line"
    );
    let codes: Vec<Vec<u8>> = records.iter().map(|r| encode(&r.residues)).collect();
    let dense = Params {
        cutoff: FLOOR as f32,
        row_cap: usize::MAX,
        ..params.clone()
    };
    let scorer = Scorer::new(&codes, &dense, embeddings, false);
    let merge = MergeSettings {
        min_support: params.min_support,
    };
    let totals = refs
        .par_iter()
        .enumerate()
        .map_init(Workspace::default, |ws, (index, reference)| {
            let (x, y) = (2 * index, 2 * index + 1);
            let (len_x, len_y) = (codes[x].len(), codes[y].len());
            let post = scorer.posterior(ws, x, y, true);
            let mut dense_post = vec![0.0f32; len_x * len_y];
            let mut row_sum = vec![0.0f64; len_x];
            let mut col_sum = vec![0.0f64; len_y];
            for i in 0..len_x {
                let (js, ps) = post.row(i);
                for (&j, &p) in js.iter().zip(ps) {
                    dense_post[i * len_y + j as usize] = p;
                    row_sum[i] += p as f64;
                    col_sum[j as usize] += p as f64;
                }
            }
            let mut totals = Totals {
                squared: post.val.iter().map(|&p| (p as f64) * (p as f64)).sum(),
                ..Totals::default()
            };
            let mut partner_x = vec![None; len_x];
            let mut aligned_y = vec![false; len_y];
            for ((&i, &j), &close) in reference.i.iter().zip(&reference.j).zip(&reference.close) {
                partner_x[i as usize] = Some((j, close));
                aligned_y[j as usize] = true;
                let p = dense_post[i as usize * len_y + j as usize] as f64;
                if !close {
                    // A pair that the reference aligns beyond 5 A is not judged.
                    totals.squared -= p * p;
                }
                if close {
                    totals.true_mass += p;
                    totals.log_match += 2.0 * p.max(FLOOR).ln();
                    totals.n_match += 2.0;
                    totals.reference += 1.0;
                }
            }
            for (i, partner) in partner_x.iter().enumerate() {
                if partner.is_none() {
                    totals.log_null += (1.0 - row_sum[i]).max(FLOOR).ln();
                    totals.n_null += 1.0;
                }
            }
            for (j, &aligned) in aligned_y.iter().enumerate() {
                if !aligned {
                    totals.log_null += (1.0 - col_sum[j]).max(FLOOR).ln();
                    totals.n_null += 1.0;
                }
            }
            let placement = align_to_columns(&dense_post, len_x, len_y, merge);
            for (i, column) in placement.iter().enumerate() {
                let Some(j) = column else { continue };
                match partner_x[i] {
                    Some((ref_j, true)) if ref_j == *j => {
                        totals.true_positive += 1.0;
                        totals.predicted += 1.0;
                    }
                    // A pair that the reference aligns beyond 5 A is not judged.
                    Some((ref_j, false)) if ref_j == *j => {}
                    _ => totals.predicted += 1.0,
                }
            }
            totals
        })
        .reduce(Totals::default, Totals::add);
    let logloss = -(totals.log_match + totals.log_null) / (totals.n_match + totals.n_null);
    let precision = totals.true_positive / totals.predicted.max(1.0);
    let recall = totals.true_positive / totals.reference.max(1.0);
    let f1 = 2.0 * precision * recall / (precision + recall).max(1e-12);
    // Brier score over all residue pairs, per reference pair: 0 is perfect,
    // 1 is what an empty posterior gets.
    let brier =
        (totals.squared - 2.0 * totals.true_mass + totals.reference) / totals.reference.max(1.0);
    format!(
        "pairs={} brier={:.5} logloss={:.5} match_ll={:.5} null_ll={:.5} precision={:.4} \
         recall={:.4} f1={:.4}",
        refs.len(),
        brier,
        logloss,
        -totals.log_match / totals.n_match.max(1.0),
        -totals.log_null / totals.n_null.max(1.0),
        precision,
        recall,
        f1
    )
}
