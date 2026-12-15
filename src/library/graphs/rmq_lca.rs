use crate::library::structures::sparse_table::SparseTable;

/// 0-indexed LCA via Euler tour + [`SparseTable`] RMQ.
/// O(n log n) build, O(1) `lca` and `dist`.
pub struct RmqLca {
    pub depth: Vec<usize>,
    first: Vec<usize>,
    st: SparseTable<(usize, usize)>,
}

impl RmqLca {
    /// Builds Euler tour + sparse table for `adj` rooted at `root`.
    pub fn new(adj: &[Vec<usize>], root: usize) -> Self {
        let n = adj.len();
        assert!(root < n);
        let mut depth = vec![0usize; n];
        let mut first = vec![usize::MAX; n];
        let mut tour = Vec::with_capacity(2 * n - 1);

        let mut stack = vec![(root, usize::MAX, 0usize)];
        first[root] = 0;
        tour.push((0usize, root));

        while let Some((u, p, i)) = stack.pop() {
            if i < adj[u].len() {
                let v = adj[u][i];
                stack.push((u, p, i + 1));
                if v != p {
                    depth[v] = depth[u] + 1;
                    first[v] = tour.len();
                    tour.push((depth[v], v));
                    stack.push((v, u, 0));
                }
            } else if p != usize::MAX {
                tour.push((depth[p], p));
            }
        }

        let st = SparseTable::new(tour);
        Self { depth, first, st }
    }

    /// Lowest common ancestor of `u` and `v` in O(1).
    pub fn lca(&self, u: usize, v: usize) -> usize {
        let l = self.first[u].min(self.first[v]);
        let r = self.first[u].max(self.first[v]);
        self.st.query(l, r).1
    }

    /// Unweighted distance (number of edges) between `u` and `v` in O(1).
    pub fn dist(&self, u: usize, v: usize) -> usize {
        let w = self.lca(u, v);
        self.depth[u] + self.depth[v] - 2 * self.depth[w]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::graphs::binary_lifting::BinaryLifting;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn random_tree(rng: &mut StdRng, n: usize) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for v in 1..n {
            let u = rng.gen_range(0..v);
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    #[test]
    fn single_vertex() {
        let rmq = RmqLca::new(&[vec![]], 0);
        assert_eq!(rmq.lca(0, 0), 0);
        assert_eq!(rmq.dist(0, 0), 0);
    }

    #[test]
    fn random_vs_binary_lifting() {
        let mut rng = StdRng::seed_from_u64(303);
        for _ in 0..200 {
            let n = rng.gen_range(1..45);
            let adj = random_tree(&mut rng, n);
            let root = rng.gen_range(0..n);
            let rmq = RmqLca::new(&adj, root);
            let bl = BinaryLifting::new(&adj, root);

            for u in 0..n {
                assert_eq!(rmq.depth[u], bl.depth[u]);
                for v in 0..n {
                    assert_eq!(rmq.lca(u, v), bl.lca(u, v));
                    assert_eq!(rmq.dist(u, v), bl.dist(u, v));
                }
            }
        }
    }
}
