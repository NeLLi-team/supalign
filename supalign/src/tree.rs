//! UPGMA guide tree and tree-based sequence weights.

/// A rooted binary tree over `n` leaves. Node ids `0..n` are leaves; internal
/// node `n + k` is created by merge `k`.
#[derive(Clone, Debug)]
pub struct Tree {
    pub n: usize,
    /// `(left, right, height)` of each merge, in creation order.
    pub merges: Vec<(usize, usize, f32)>,
}

/// Average-linkage clustering of a symmetric distance matrix (`n x n`, row-major).
pub fn upgma(n: usize, dist: &[f32]) -> Tree {
    assert_eq!(dist.len(), n * n);
    let mut d = dist.to_vec();
    let mut active: Vec<usize> = (0..n).collect();
    let mut id: Vec<usize> = (0..n).collect();
    let mut size = vec![1usize; n];
    let mut merges = Vec::with_capacity(n.saturating_sub(1));
    while active.len() > 1 {
        let (mut best, mut bi, mut bj) = (f32::INFINITY, 0, 1);
        for (a, &i) in active.iter().enumerate() {
            for &j in &active[a + 1..] {
                let v = d[i * n + j];
                if v < best {
                    best = v;
                    bi = i;
                    bj = j;
                }
            }
        }
        let (si, sj) = (size[bi] as f32, size[bj] as f32);
        for &k in &active {
            if k != bi && k != bj {
                let v = (si * d[bi * n + k] + sj * d[bj * n + k]) / (si + sj);
                d[bi * n + k] = v;
                d[k * n + bi] = v;
            }
        }
        merges.push((id[bi], id[bj], best * 0.5));
        id[bi] = n + merges.len() - 1;
        size[bi] += size[bj];
        active.retain(|&k| k != bj);
    }
    Tree { n, merges }
}

impl Tree {
    /// ClustalW-style weights: each branch length is shared equally by the
    /// leaves below it. Weights are scaled to mean 1 and floored at `floor`.
    pub fn weights(&self, floor: f32) -> Vec<f32> {
        let n = self.n;
        if n == 1 {
            return vec![1.0];
        }
        let total = n + self.merges.len();
        let mut height = vec![0.0f32; total];
        let mut leaves = vec![1usize; total];
        let mut parent = vec![usize::MAX; total];
        for (k, &(left, right, h)) in self.merges.iter().enumerate() {
            let node = n + k;
            height[node] = h.max(height[left]).max(height[right]);
            leaves[node] = leaves[left] + leaves[right];
            parent[left] = node;
            parent[right] = node;
        }
        let mut weights = vec![0.0f32; n];
        for (leaf, weight) in weights.iter_mut().enumerate() {
            let mut node = leaf;
            while parent[node] != usize::MAX {
                let up = parent[node];
                *weight += (height[up] - height[node]) / leaves[node] as f32;
                node = up;
            }
        }
        let mean = weights.iter().sum::<f32>() / n as f32;
        if mean <= 0.0 {
            return vec![1.0; n];
        }
        let mut scaled: Vec<f32> = weights.iter().map(|w| (w / mean).max(floor)).collect();
        let mean = scaled.iter().sum::<f32>() / n as f32;
        scaled.iter_mut().for_each(|w| *w /= mean);
        scaled
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn upgma_joins_closest_pair_first_and_weights_isolated_leaf_higher() {
        // Leaves 0 and 1 are close; leaf 2 is far from both.
        #[rustfmt::skip]
        let dist = [
            0.0, 0.2, 0.8,
            0.2, 0.0, 0.8,
            0.8, 0.8, 0.0,
        ];
        let tree = upgma(3, &dist);
        assert_eq!(tree.merges[0].0.min(tree.merges[0].1), 0);
        assert_eq!(tree.merges[0].0.max(tree.merges[0].1), 1);
        assert_eq!(tree.merges[1].0.max(tree.merges[1].1), 3);
        let weights = tree.weights(0.0);
        assert!(weights[2] > weights[0]);
        assert!((weights[0] - weights[1]).abs() < 1e-6);
        assert!((weights.iter().sum::<f32>() - 3.0).abs() < 1e-4);
    }
}
