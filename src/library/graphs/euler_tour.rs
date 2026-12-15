/// 0-indexed Euler tour flattening a rooted tree to 1D via iterative DFS.
/// Invariant: `[tin[u], tout[u])` is `u`'s entire subtree, `tout[u] - tin[u]` is its
/// size, `order[tin[u]] == u`, and `parent[root] == usize::MAX`.
pub struct EulerTour {
    pub tin: Vec<usize>,
    pub tout: Vec<usize>,
    pub order: Vec<usize>,
    pub depth: Vec<usize>,
    pub parent: Vec<usize>,
}

impl EulerTour {
    /// Builds the Euler tour of `adj` rooted at `root` in O(n).
    pub fn new(adj: &[Vec<usize>], root: usize) -> Self {
        let n = adj.len();
        assert!(root < n);
        let mut tin = vec![0; n];
        let mut tout = vec![0; n];
        let mut order = Vec::with_capacity(n);
        let mut depth = vec![0; n];
        let mut parent = vec![usize::MAX; n];

        let mut stack = vec![(root, usize::MAX, 0usize)];
        tin[root] = 0;
        order.push(root);

        while let Some((u, p, i)) = stack.pop() {
            if i < adj[u].len() {
                let v = adj[u][i];
                stack.push((u, p, i + 1));
                if v != p {
                    parent[v] = u;
                    depth[v] = depth[u] + 1;
                    tin[v] = order.len();
                    order.push(v);
                    stack.push((v, u, 0));
                }
            } else {
                tout[u] = order.len();
            }
        }

        Self {
            tin,
            tout,
            order,
            depth,
            parent,
        }
    }

    /// Half-open `[l, r)` subtree range of `u` in `order`.
    pub fn subtree_range(&self, u: usize) -> (usize, usize) {
        (self.tin[u], self.tout[u])
    }

    /// Number of vertices in `u`'s subtree.
    pub fn subtree_size(&self, u: usize) -> usize {
        self.tout[u] - self.tin[u]
    }

    /// Returns `true` iff `u` is an ancestor of `v` (including `u == v`).
    pub fn is_ancestor(&self, u: usize, v: usize) -> bool {
        self.tin[u] <= self.tin[v] && self.tout[v] <= self.tout[u]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::HashSet;

    fn random_tree(rng: &mut StdRng, n: usize) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for v in 1..n {
            let u = rng.gen_range(0..v);
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    fn collect_subtree_brute(adj: &[Vec<usize>], root: usize, target: usize) -> HashSet<usize> {
        let mut parent = vec![usize::MAX; adj.len()];
        let mut stk = vec![(root, usize::MAX)];
        while let Some((u, p)) = stk.pop() {
            parent[u] = p;
            for &v in &adj[u] {
                if v != p {
                    stk.push((v, u));
                }
            }
        }
        let mut res = HashSet::new();
        let mut stk = vec![target];
        while let Some(u) = stk.pop() {
            res.insert(u);
            for &v in &adj[u] {
                if v != parent[u] {
                    stk.push(v);
                }
            }
        }
        res
    }

    #[test]
    fn single_vertex() {
        let et = EulerTour::new(&[vec![]], 0);
        assert_eq!(et.tin, vec![0]);
        assert_eq!(et.tout, vec![1]);
        assert_eq!(et.order, vec![0]);
        assert_eq!(et.depth, vec![0]);
        assert_eq!(et.parent, vec![usize::MAX]);
        assert_eq!(et.subtree_range(0), (0, 1));
        assert_eq!(et.subtree_size(0), 1);
        assert!(et.is_ancestor(0, 0));
    }

    #[test]
    fn random_trees_vs_brute() {
        let mut rng = StdRng::seed_from_u64(101);
        for _ in 0..200 {
            let n = rng.gen_range(1..40);
            let adj = random_tree(&mut rng, n);
            let root = rng.gen_range(0..n);
            let et = EulerTour::new(&adj, root);

            assert_eq!(et.order.len(), n);
            assert_eq!(et.parent[root], usize::MAX);
            assert_eq!(et.depth[root], 0);

            for u in 0..n {
                assert_eq!(et.order[et.tin[u]], u);
                let (l, r) = et.subtree_range(u);
                assert_eq!(r - l, et.subtree_size(u));
                let got: HashSet<usize> = et.order[l..r].iter().copied().collect();
                let want = collect_subtree_brute(&adj, root, u);
                assert_eq!(got, want);

                for v in 0..n {
                    assert_eq!(et.is_ancestor(u, v), want.contains(&v));
                }
            }
        }
    }
}
