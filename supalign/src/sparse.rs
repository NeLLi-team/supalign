//! Sparse posterior matrices in compressed-row form.

/// Posterior match probabilities of one ordered sequence pair.
///
/// Row `i` holds the residues `j` of the second sequence that residue `i` of the
/// first sequence aligns to with probability at or above the cutoff, in
/// increasing `j`.
#[derive(Clone, Debug, Default)]
pub struct SparseMat {
    pub nrows: usize,
    pub ncols: usize,
    pub row_ptr: Vec<u32>,
    pub col: Vec<u32>,
    pub val: Vec<f32>,
}

impl SparseMat {
    pub fn with_rows(nrows: usize, ncols: usize) -> Self {
        let mut row_ptr = Vec::with_capacity(nrows + 1);
        row_ptr.push(0);
        Self {
            nrows,
            ncols,
            row_ptr,
            col: Vec::new(),
            val: Vec::new(),
        }
    }

    /// Close the row that entries were pushed to since the last call.
    pub fn finish_row(&mut self) {
        self.row_ptr.push(self.col.len() as u32);
    }

    #[inline]
    pub fn push(&mut self, col: u32, val: f32) {
        self.col.push(col);
        self.val.push(val);
    }

    #[inline]
    pub fn row(&self, i: usize) -> (&[u32], &[f32]) {
        let start = self.row_ptr[i] as usize;
        let end = self.row_ptr[i + 1] as usize;
        (&self.col[start..end], &self.val[start..end])
    }

    /// Keep only the `cap` largest entries of the row that is still open
    /// (entries pushed since the last `finish_row`), in column order.
    pub fn cap_open_row(&mut self, cap: usize) {
        let start = *self.row_ptr.last().unwrap() as usize;
        let len = self.col.len() - start;
        if len <= cap {
            return;
        }
        let mut order: Vec<usize> = (start..start + len).collect();
        order.select_nth_unstable_by(cap, |&a, &b| self.val[b].total_cmp(&self.val[a]));
        order.truncate(cap);
        order.sort_unstable();
        for (slot, &from) in order.iter().enumerate() {
            self.col[start + slot] = self.col[from];
            self.val[start + slot] = self.val[from];
        }
        self.col.truncate(start + cap);
        self.val.truncate(start + cap);
    }

    pub fn nnz(&self) -> usize {
        self.col.len()
    }

    /// Sum of all stored probabilities: the expected number of aligned pairs.
    pub fn mass(&self) -> f32 {
        self.val.iter().sum()
    }

    pub fn transpose(&self) -> SparseMat {
        let mut counts = vec![0u32; self.ncols + 1];
        for &c in &self.col {
            counts[c as usize + 1] += 1;
        }
        for j in 0..self.ncols {
            counts[j + 1] += counts[j];
        }
        let row_ptr = counts.clone();
        let mut next = counts;
        let mut col = vec![0u32; self.col.len()];
        let mut val = vec![0f32; self.val.len()];
        for i in 0..self.nrows {
            let (cols, vals) = self.row(i);
            for (&c, &v) in cols.iter().zip(vals) {
                let slot = next[c as usize] as usize;
                col[slot] = i as u32;
                val[slot] = v;
                next[c as usize] += 1;
            }
        }
        SparseMat {
            nrows: self.ncols,
            ncols: self.nrows,
            row_ptr,
            col,
            val,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cap_keeps_largest_entries_in_column_order() {
        let mut m = SparseMat::with_rows(1, 6);
        for (col, val) in [(0, 0.1), (1, 0.5), (2, 0.05), (4, 0.3), (5, 0.2)] {
            m.push(col, val);
        }
        m.cap_open_row(3);
        m.finish_row();
        assert_eq!(m.row(0), (&[1u32, 4, 5][..], &[0.5f32, 0.3, 0.2][..]));
    }

    #[test]
    fn transpose_round_trips() {
        let mut m = SparseMat::with_rows(3, 4);
        m.push(1, 0.5);
        m.push(3, 0.25);
        m.finish_row();
        m.finish_row();
        m.push(0, 0.75);
        m.push(1, 0.125);
        m.finish_row();
        let t = m.transpose();
        assert_eq!(t.nrows, 4);
        assert_eq!(t.row(1), (&[0u32, 2][..], &[0.5f32, 0.125][..]));
        let back = t.transpose();
        assert_eq!(back.row_ptr, m.row_ptr);
        assert_eq!(back.col, m.col);
        assert_eq!(back.val, m.val);
    }
}
