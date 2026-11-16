//! Progressive alignment along the guide tree by maximum expected accuracy.
//!
//! Two groups are merged by a dynamic programme over their columns. The score
//! of matching two columns is the weighted sum of the posterior probabilities
//! of all residue pairs they would bring together.

use crate::consistency::PairTable;
use crate::tree::Tree;

/// A partial alignment: for each member sequence, the column of every residue.
#[derive(Clone, Debug)]
pub struct Group {
    pub members: Vec<usize>,
    pub cols: Vec<Vec<u32>>,
    pub ncols: usize,
}

impl Group {
    pub fn leaf(seq: usize, len: usize) -> Self {
        Self {
            members: vec![seq],
            cols: vec![(0..len as u32).collect()],
            ncols: len,
        }
    }
}

/// Settings of the column dynamic programme.
#[derive(Clone, Copy, Debug)]
pub struct MergeSettings {
    /// Column pairs need more than this total support to be matched.
    pub min_support: f32,
}

/// Align all sequences by merging groups in guide-tree order.
pub fn progressive(
    tree: &Tree,
    table: &PairTable,
    weights: &[f32],
    lens: &[usize],
    settings: MergeSettings,
) -> Group {
    let n = tree.n;
    build(
        n + tree.merges.len() - 1,
        tree,
        table,
        weights,
        lens,
        settings,
    )
}

fn build(
    node: usize,
    tree: &Tree,
    table: &PairTable,
    weights: &[f32],
    lens: &[usize],
    settings: MergeSettings,
) -> Group {
    if node < tree.n {
        return Group::leaf(node, lens[node]);
    }
    let (left, right, _) = tree.merges[node - tree.n];
    let (a, b) = rayon::join(
        || build(left, tree, table, weights, lens, settings),
        || build(right, tree, table, weights, lens, settings),
    );
    merge(&a, &b, table, weights, settings)
}

/// Iterative refinement: split the alignment at every tree edge, realign the
/// two parts against each other, and repeat for `passes` rounds.
///
/// A realignment keeps the alignment inside each part and re-pairs their
/// columns by the same dynamic programme as the progressive stage. The old
/// pairing is one of the candidates, so the summed posterior support of the
/// alignment never decreases.
pub fn refine(
    mut group: Group,
    tree: &Tree,
    table: &PairTable,
    weights: &[f32],
    settings: MergeSettings,
    passes: usize,
) -> Group {
    let n = tree.n;
    if n < 3 {
        return group;
    }
    // Leaves below every internal node.
    let mut leaves: Vec<Vec<usize>> = (0..n).map(|leaf| vec![leaf]).collect();
    for &(left, right, _) in &tree.merges {
        let mut below = leaves[left].clone();
        below.extend_from_slice(&leaves[right]);
        leaves.push(below);
    }
    for _ in 0..passes {
        // Every edge except the two at the root, which give the same split twice.
        for below in &leaves[..leaves.len() - 1] {
            let mut inside = vec![false; n];
            below.iter().for_each(|&leaf| inside[leaf] = true);
            let part_a = restrict(&group, |seq| inside[seq]);
            let part_b = restrict(&group, |seq| !inside[seq]);
            if part_a.members.is_empty() || part_b.members.is_empty() {
                continue;
            }
            group = merge(&part_a, &part_b, table, weights, settings);
        }
    }
    group
}

/// The alignment of the members selected by `keep`, without the columns that
/// become empty.
fn restrict(group: &Group, keep: impl Fn(usize) -> bool) -> Group {
    let mut used = vec![false; group.ncols];
    let mut members = Vec::new();
    for (seq, cols) in group.members.iter().zip(&group.cols) {
        if keep(*seq) {
            members.push(*seq);
            cols.iter().for_each(|&c| used[c as usize] = true);
        }
    }
    let (index, ncols) = dense_index(&used);
    let cols = group
        .members
        .iter()
        .zip(&group.cols)
        .filter(|(seq, _)| keep(**seq))
        .map(|(_, cols)| cols.iter().map(|&c| index[c as usize]).collect())
        .collect();
    Group {
        members,
        cols,
        ncols,
    }
}

/// Merge two groups into one alignment.
///
/// Only columns with posterior support in the other group enter the dynamic
/// programme; the remaining columns are placed between them in their own order.
pub fn merge(
    a: &Group,
    b: &Group,
    table: &PairTable,
    weights: &[f32],
    settings: MergeSettings,
) -> Group {
    let active_a = active_columns(a, b, table);
    let active_b = active_columns(b, a, table);
    let (index_a, la) = dense_index(&active_a);
    let (index_b, lb) = dense_index(&active_b);
    let mut support = vec![0.0f32; la * lb];
    for (x, cols_a) in a.members.iter().zip(&a.cols) {
        for (y, cols_b) in b.members.iter().zip(&b.cols) {
            let mat = table.get(*x, *y);
            let pair_weight = weights[*x] * weights[*y];
            for (i, &ca) in cols_a.iter().enumerate() {
                let (js, ps) = mat.row(i);
                if js.is_empty() {
                    continue;
                }
                let da = index_a[ca as usize] as usize;
                let row = &mut support[da * lb..(da + 1) * lb];
                for (&j, &p) in js.iter().zip(ps) {
                    row[index_b[cols_b[j as usize] as usize] as usize] += pair_weight * p;
                }
            }
        }
    }
    let trace = column_dp(&support, la, lb, settings);
    let steps = trace_steps(&trace, la, lb);
    apply_steps(a, b, &steps, &active_a, &active_b)
}

/// Flag the columns of `a` that hold a residue with a posterior entry to `b`.
fn active_columns(a: &Group, b: &Group, table: &PairTable) -> Vec<bool> {
    let mut active = vec![false; a.ncols];
    for (x, cols_a) in a.members.iter().zip(&a.cols) {
        for y in &b.members {
            let mat = table.get(*x, *y);
            for (i, &ca) in cols_a.iter().enumerate() {
                if mat.row_ptr[i] != mat.row_ptr[i + 1] {
                    active[ca as usize] = true;
                }
            }
        }
    }
    active
}

/// Number the flagged columns consecutively; returns the index map and the count.
fn dense_index(active: &[bool]) -> (Vec<u32>, usize) {
    let mut index = vec![u32::MAX; active.len()];
    let mut count = 0usize;
    for (slot, &flag) in index.iter_mut().zip(active) {
        if flag {
            *slot = count as u32;
            count += 1;
        }
    }
    (index, count)
}

const DIAG: u8 = 0;
const UP: u8 = 1;
const LEFT: u8 = 2;

/// Fill the traceback matrix (`la x lb`) of the best column pairing.
fn column_dp(support: &[f32], la: usize, lb: usize, settings: MergeSettings) -> Vec<u8> {
    let mut trace = vec![0u8; la * lb];
    let mut best = vec![0.0f32; lb + 1];
    for i in 0..la {
        let row = &support[i * lb..(i + 1) * lb];
        let trace_row = &mut trace[i * lb..(i + 1) * lb];
        let mut diag = 0.0f32;
        let mut left = 0.0f32;
        for j in 0..lb {
            let up = best[j + 1];
            let matched = diag + row[j];
            let (value, dir) = if row[j] > settings.min_support && matched >= up && matched >= left
            {
                (matched, DIAG)
            } else if up >= left {
                (up, UP)
            } else {
                (left, LEFT)
            };
            diag = up;
            best[j + 1] = value;
            left = value;
            trace_row[j] = dir;
        }
    }
    trace
}

/// Walk the traceback: steps over the active columns, first to last, as
/// (takes a column of a, takes a column of b).
fn trace_steps(trace: &[u8], la: usize, lb: usize) -> Vec<(bool, bool)> {
    let mut steps: Vec<(bool, bool)> = Vec::with_capacity(la + lb);
    let (mut i, mut j) = (la, lb);
    while i > 0 && j > 0 {
        match trace[(i - 1) * lb + (j - 1)] {
            DIAG => {
                steps.push((true, true));
                i -= 1;
                j -= 1;
            }
            UP => {
                steps.push((true, false));
                i -= 1;
            }
            _ => {
                steps.push((false, true));
                j -= 1;
            }
        }
    }
    steps.extend(std::iter::repeat_n((true, false), i));
    steps.extend(std::iter::repeat_n((false, true), j));
    steps.reverse();
    steps
}

/// Build the merged group from the steps over active columns. Inactive columns
/// keep their order and are placed just before the next active column of their
/// own group.
fn apply_steps(
    a: &Group,
    b: &Group,
    steps: &[(bool, bool)],
    active_a: &[bool],
    active_b: &[bool],
) -> Group {
    let mut map_a = vec![0u32; a.ncols];
    let mut map_b = vec![0u32; b.ncols];
    let (mut ia, mut ib, mut col) = (0usize, 0usize, 0u32);
    // Advance over inactive columns of one group, giving each its own column.
    let skip_inactive = |next: &mut usize, active: &[bool], map: &mut [u32], col: &mut u32| {
        while *next < active.len() && !active[*next] {
            map[*next] = *col;
            *col += 1;
            *next += 1;
        }
    };
    for &(in_a, in_b) in steps {
        if in_a {
            skip_inactive(&mut ia, active_a, &mut map_a, &mut col);
        }
        if in_b {
            skip_inactive(&mut ib, active_b, &mut map_b, &mut col);
        }
        if in_a {
            map_a[ia] = col;
            ia += 1;
        }
        if in_b {
            map_b[ib] = col;
            ib += 1;
        }
        col += 1;
    }
    skip_inactive(&mut ia, active_a, &mut map_a, &mut col);
    skip_inactive(&mut ib, active_b, &mut map_b, &mut col);
    debug_assert!(ia == a.ncols && ib == b.ncols);

    let mut members = a.members.clone();
    members.extend_from_slice(&b.members);
    let remap = |cols: &Vec<u32>, map: &[u32]| cols.iter().map(|&c| map[c as usize]).collect();
    let mut cols: Vec<Vec<u32>> = a.cols.iter().map(|c| remap(c, &map_a)).collect();
    cols.extend(b.cols.iter().map(|c| remap(c, &map_b)));
    Group {
        members,
        cols,
        ncols: col as usize,
    }
}

/// Align one sequence to existing columns. `support` is row-major
/// `len x ncols`: the evidence that residue `i` belongs to column `c`.
/// Returns the column of each residue, or `None` for residues left unmatched.
pub fn align_to_columns(
    support: &[f32],
    len: usize,
    ncols: usize,
    settings: MergeSettings,
) -> Vec<Option<u32>> {
    let trace = column_dp(support, len, ncols, settings);
    let mut placement = vec![None; len];
    let (mut i, mut c) = (0usize, 0u32);
    for (in_seq, in_cols) in trace_steps(&trace, len, ncols) {
        if in_seq && in_cols {
            placement[i] = Some(c);
        }
        i += in_seq as usize;
        c += in_cols as u32;
    }
    placement
}

/// Render the aligned rows in sequence-index order.
pub fn render(group: &Group, residues: &[&[u8]]) -> Vec<Vec<u8>> {
    let mut rows = vec![Vec::new(); residues.len()];
    for (seq, cols) in group.members.iter().zip(&group.cols) {
        let mut row = vec![b'-'; group.ncols];
        for (&col, &residue) in cols.iter().zip(residues[*seq]) {
            row[col as usize] = residue;
        }
        rows[*seq] = row;
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse::SparseMat;

    /// Two sequences of four residues; residues 1 and 2 of the first align to
    /// residues 2 and 3 of the second, the rest have no support.
    #[test]
    fn merge_matches_supported_columns_and_keeps_all_residues() {
        let mut upper = SparseMat::with_rows(4, 4);
        upper.finish_row();
        upper.push(2, 0.9);
        upper.finish_row();
        upper.push(3, 0.8);
        upper.finish_row();
        upper.finish_row();
        let table = PairTable::from_upper(2, vec![upper]);
        let merged = merge(
            &Group::leaf(0, 4),
            &Group::leaf(1, 4),
            &table,
            &[1.0, 1.0],
            MergeSettings { min_support: 0.0 },
        );
        let rows = render(&merged, &[b"ABCD", b"WXYZ"]);
        assert_eq!(rows[0].iter().filter(|&&c| c != b'-').count(), 4);
        assert_eq!(rows[1].iter().filter(|&&c| c != b'-').count(), 4);
        let column_of = |row: &[u8], residue: u8| row.iter().position(|&c| c == residue).unwrap();
        assert_eq!(column_of(&rows[0], b'B'), column_of(&rows[1], b'Y'));
        assert_eq!(column_of(&rows[0], b'C'), column_of(&rows[1], b'Z'));
        assert_ne!(column_of(&rows[0], b'A'), column_of(&rows[1], b'W'));
    }

    #[test]
    fn restrict_drops_empty_columns_and_keeps_order() {
        let group = Group {
            members: vec![0, 1, 2],
            cols: vec![vec![0, 2, 5], vec![1, 2, 3], vec![4, 5, 6]],
            ncols: 7,
        };
        let part = restrict(&group, |seq| seq != 1);
        assert_eq!(part.members, vec![0, 2]);
        assert_eq!(part.cols, vec![vec![0, 1, 3], vec![2, 3, 4]]);
        assert_eq!(part.ncols, 5);
    }
}
