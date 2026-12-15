use crate::library::structures::segment_trees::monoid::Monoid;

/// 0-indexed binary lifting on a rooted tree; O(n log n) build, O(log n) queries.
/// Uses iterative DFS + doubling table (`up[0][root] = root`).
pub struct BinaryLifting {
    pub depth: Vec<usize>,
    pub tin: Vec<usize>,
    pub tout: Vec<usize>,
    up: Vec<Vec<usize>>,
    log: usize,
}

impl BinaryLifting {
    /// Builds binary lifting tables for `adj` rooted at `root`.
    pub fn new(adj: &[Vec<usize>], root: usize) -> Self {
        let n = adj.len();
        assert!(root < n);
        let log = (usize::BITS - n.leading_zeros()).max(1) as usize;

        let mut depth = vec![0; n];
        let mut tin = vec![0; n];
        let mut tout = vec![0; n];
        let mut up = vec![vec![root; n]; log];

        let mut timer = 0usize;
        let mut stack = vec![(root, root, 0usize)];
        tin[root] = timer;
        timer += 1;

        while let Some((u, p, i)) = stack.pop() {
            if i < adj[u].len() {
                let v = adj[u][i];
                stack.push((u, p, i + 1));
                if v != p {
                    up[0][v] = u;
                    depth[v] = depth[u] + 1;
                    tin[v] = timer;
                    timer += 1;
                    stack.push((v, u, 0));
                }
            } else {
                tout[u] = timer;
            }
        }

        for j in 1..log {
            for u in 0..n {
                let mid = up[j - 1][u];
                up[j][u] = up[j - 1][mid];
            }
        }

        Self {
            depth,
            tin,
            tout,
            up,
            log,
        }
    }

    /// Returns `true` iff `u` is an ancestor of `v` (including `u == v`).
    pub fn is_ancestor(&self, u: usize, v: usize) -> bool {
        self.tin[u] <= self.tin[v] && self.tout[v] <= self.tout[u]
    }

    /// Returns the `k`-th ancestor of `u` (`k == 0` gives `Some(u)`), or `None` if `k > depth[u]`.
    pub fn kth_ancestor(&self, mut u: usize, k: usize) -> Option<usize> {
        if k > self.depth[u] {
            return None;
        }
        let mut rem = k;
        let mut j = 0;
        while rem > 0 {
            if rem & 1 == 1 {
                u = self.up[j][u];
            }
            rem >>= 1;
            j += 1;
        }
        Some(u)
    }

    /// Lowest common ancestor of `u` and `v` in O(log n).
    pub fn lca(&self, mut u: usize, mut v: usize) -> usize {
        if self.depth[u] < self.depth[v] {
            std::mem::swap(&mut u, &mut v);
        }
        let diff = self.depth[u] - self.depth[v];
        for j in 0..self.log {
            if (diff >> j) & 1 == 1 {
                u = self.up[j][u];
            }
        }
        if u == v {
            return u;
        }
        for j in (0..self.log).rev() {
            if self.up[j][u] != self.up[j][v] {
                u = self.up[j][u];
                v = self.up[j][v];
            }
        }
        self.up[0][u]
    }

    /// Unweighted distance (number of edges) between `u` and `v`.
    pub fn dist(&self, u: usize, v: usize) -> usize {
        let w = self.lca(u, v);
        self.depth[u] + self.depth[v] - 2 * self.depth[w]
    }

    /// Returns the `k`-th vertex (0-indexed) on the path from `u` to `v`, or `None` if `k > dist(u, v)`.
    pub fn kth_on_path(&self, u: usize, v: usize, k: usize) -> Option<usize> {
        let w = self.lca(u, v);
        let du = self.depth[u] - self.depth[w];
        let dv = self.depth[v] - self.depth[w];
        if k <= du {
            self.kth_ancestor(u, k)
        } else if k <= du + dv {
            self.kth_ancestor(v, du + dv - k)
        } else {
            None
        }
    }
}

/// Binary lifting with monoid path aggregates on static vertex values.
/// `query_path(u, v)` folds vertex values in order along the directed path `u -> ... -> v`
/// (both endpoints inclusive), supporting any associative `Monoid` (commutative or not).
pub struct BinaryLiftingMonoid<M: Monoid> {
    pub bl: BinaryLifting,
    vals: Vec<M::Val>,
    up_agg: Vec<Vec<M::Val>>,
    down_agg: Vec<Vec<M::Val>>,
}

impl<M: Monoid> BinaryLiftingMonoid<M> {
    /// Builds binary lifting and monoid jump tables in O(n log n).
    pub fn new(adj: &[Vec<usize>], root: usize, vals: Vec<M::Val>) -> Self {
        assert_eq!(adj.len(), vals.len());
        let bl = BinaryLifting::new(adj, root);
        let n = adj.len();
        let log = bl.log;

        let mut up_agg = vec![vals.clone(); log];
        let mut down_agg = vec![vals.clone(); log];
        for j in 1..log {
            for u in 0..n {
                let mid = bl.up[j - 1][u];
                up_agg[j][u] = M::op(up_agg[j - 1][u], up_agg[j - 1][mid]);
                down_agg[j][u] = M::op(down_agg[j - 1][mid], down_agg[j - 1][u]);
            }
        }

        Self {
            bl,
            vals,
            up_agg,
            down_agg,
        }
    }

    /// Monoid product of vertex values along the directed path `u -> ... -> v` (inclusive).
    pub fn query_path(&self, mut u: usize, mut v: usize) -> M::Val {
        let w = self.bl.lca(u, v);
        let du = self.bl.depth[u] - self.bl.depth[w];
        let dv = self.bl.depth[v] - self.bl.depth[w];

        let mut left = M::id();
        for j in 0..self.bl.log {
            if (du >> j) & 1 == 1 {
                left = M::op(left, self.up_agg[j][u]);
                u = self.bl.up[j][u];
            }
        }

        let mut right = M::id();
        for j in 0..self.bl.log {
            if (dv >> j) & 1 == 1 {
                right = M::op(self.down_agg[j][v], right);
                v = self.bl.up[j][v];
            }
        }

        M::op(M::op(left, self.vals[w]), right)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::monoid::{KadaneMonoid, KadaneVal};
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

    fn path_brute(adj: &[Vec<usize>], u: usize, v: usize) -> Vec<usize> {
        let n = adj.len();
        let mut parent = vec![usize::MAX; n];
        let mut stk = vec![u];
        parent[u] = u;
        while let Some(x) = stk.pop() {
            if x == v {
                break;
            }
            for &y in &adj[x] {
                if parent[y] == usize::MAX {
                    parent[y] = x;
                    stk.push(y);
                }
            }
        }
        let mut path = Vec::new();
        let mut cur = v;
        while cur != u {
            path.push(cur);
            cur = parent[cur];
        }
        path.push(u);
        path.reverse();
        path
    }

    #[test]
    fn single_vertex() {
        let bl = BinaryLifting::new(&[vec![]], 0);
        assert_eq!(bl.lca(0, 0), 0);
        assert_eq!(bl.dist(0, 0), 0);
        assert!(bl.is_ancestor(0, 0));
        assert_eq!(bl.kth_ancestor(0, 0), Some(0));
        assert_eq!(bl.kth_ancestor(0, 1), None);
        assert_eq!(bl.kth_on_path(0, 0, 0), Some(0));
        assert_eq!(bl.kth_on_path(0, 0, 1), None);
    }

    #[test]
    fn random_vs_brute() {
        let mut rng = StdRng::seed_from_u64(202);
        for _ in 0..150 {
            let n = rng.gen_range(1..35);
            let adj = random_tree(&mut rng, n);
            let root = rng.gen_range(0..n);
            let bl = BinaryLifting::new(&adj, root);

            let raw_vals: Vec<i64> = (0..n).map(|_| rng.gen_range(-50..=50)).collect();
            let vals: Vec<KadaneVal> = raw_vals.iter().map(|&x| KadaneVal::single(x)).collect();
            let blm = BinaryLiftingMonoid::<KadaneMonoid>::new(&adj, root, vals);

            for _ in 0..30 {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                let path = path_brute(&adj, u, v);
                let path_ru = path_brute(&adj, root, u);
                let path_rv = path_brute(&adj, root, v);

                let mut want_lca = root;
                for i in 0..path_ru.len().min(path_rv.len()) {
                    if path_ru[i] == path_rv[i] {
                        want_lca = path_ru[i];
                    } else {
                        break;
                    }
                }
                assert_eq!(bl.lca(u, v), want_lca);
                assert_eq!(bl.dist(u, v), path.len() - 1);
                assert_eq!(bl.is_ancestor(u, v), path_rv.contains(&u));

                let k = rng.gen_range(0..n + 2);
                let want_anc = if k < path_ru.len() {
                    Some(path_ru[path_ru.len() - 1 - k])
                } else {
                    None
                };
                assert_eq!(bl.kth_ancestor(u, k), want_anc);
                assert_eq!(bl.kth_on_path(u, v, k), path.get(k).copied());

                let mut want_kadane = KadaneMonoid::id();
                for &x in &path {
                    want_kadane = KadaneMonoid::op(want_kadane, KadaneVal::single(raw_vals[x]));
                }
                assert_eq!(blm.query_path(u, v), want_kadane);
            }
        }
    }
}
