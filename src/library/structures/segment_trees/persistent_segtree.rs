use crate::library::structures::segment_trees::monoid::{Monoid, SumMonoid};

#[derive(Copy, Clone)]
struct Node<V> {
    val: V,
    left: usize,
    right: usize,
}

/// Arena-allocated persistent segment tree over 0-indexed `[0, n)` with half-open `[l, r)` queries.
/// Each `set`/`update` returns a new root handle in O(log n) time and nodes without mutating older roots.
pub struct PersistentSegTree<M: Monoid> {
    n: usize,
    nodes: Vec<Node<M::Val>>,
}

impl<M: Monoid> Clone for PersistentSegTree<M> {
    fn clone(&self) -> Self {
        Self {
            n: self.n,
            nodes: self.nodes.clone(),
        }
    }
}

impl<M: Monoid> PersistentSegTree<M> {
    /// Creates an empty tree over `[0, n)` and returns `(tree, initial_root)`.
    pub fn new(n: usize) -> (Self, usize) {
        let tree = Self {
            n,
            nodes: vec![Node {
                val: M::id(),
                left: 0,
                right: 0,
            }],
        };
        (tree, 0)
    }

    pub fn from_slice(a: &[M::Val]) -> (Self, usize) {
        if a.is_empty() {
            return Self::new(0);
        }
        let mut tree = Self {
            n: a.len(),
            nodes: Vec::with_capacity(2 * a.len() + 1),
        };
        tree.nodes.push(Node {
            val: M::id(),
            left: 0,
            right: 0,
        });
        let root = tree.build(a, 0, a.len());
        (tree, root)
    }

    fn build(&mut self, a: &[M::Val], tl: usize, tr: usize) -> usize {
        if tl + 1 == tr {
            let id = self.nodes.len();
            self.nodes.push(Node {
                val: a[tl],
                left: 0,
                right: 0,
            });
            return id;
        }
        let mid = tl + (tr - tl) / 2;
        let left = self.build(a, tl, mid);
        let right = self.build(a, mid, tr);
        let val = M::op(self.nodes[left].val, self.nodes[right].val);
        let id = self.nodes.len();
        self.nodes.push(Node { val, left, right });
        id
    }

    /// Returns a new root with `a[idx] = val`.
    pub fn set(&mut self, root: usize, idx: usize, val: M::Val) -> usize {
        assert!(idx < self.n);
        self.modify_rec(root, 0, self.n, idx, val, true)
    }

    /// Returns a new root with `a[idx] = M::op(a[idx], val)`.
    pub fn update(&mut self, root: usize, idx: usize, val: M::Val) -> usize {
        assert!(idx < self.n);
        self.modify_rec(root, 0, self.n, idx, val, false)
    }

    fn modify_rec(
        &mut self,
        node: usize,
        tl: usize,
        tr: usize,
        idx: usize,
        val: M::Val,
        is_set: bool,
    ) -> usize {
        if tl + 1 == tr {
            let new_val = if is_set {
                val
            } else {
                M::op(self.nodes[node].val, val)
            };
            let id = self.nodes.len();
            self.nodes.push(Node {
                val: new_val,
                left: 0,
                right: 0,
            });
            return id;
        }
        let mid = tl + (tr - tl) / 2;
        let (mut left, mut right) = (self.nodes[node].left, self.nodes[node].right);
        if idx < mid {
            left = self.modify_rec(left, tl, mid, idx, val, is_set);
        } else {
            right = self.modify_rec(right, mid, tr, idx, val, is_set);
        }
        let new_val = M::op(self.nodes[left].val, self.nodes[right].val);
        let id = self.nodes.len();
        self.nodes.push(Node {
            val: new_val,
            left,
            right,
        });
        id
    }

    pub fn get(&self, root: usize, idx: usize) -> M::Val {
        assert!(idx < self.n);
        let mut node = root;
        let mut tl = 0;
        let mut tr = self.n;
        while node != 0 && tl + 1 < tr {
            let mid = tl + (tr - tl) / 2;
            if idx < mid {
                node = self.nodes[node].left;
                tr = mid;
            } else {
                node = self.nodes[node].right;
                tl = mid;
            }
        }
        self.nodes[node].val
    }

    /// Queries the monoid product over `[l, r)` at version `root`.
    pub fn query(&self, root: usize, l: usize, r: usize) -> M::Val {
        assert!(l <= r && r <= self.n);
        if l == r || self.n == 0 {
            return M::id();
        }
        self.query_rec(root, 0, self.n, l, r)
    }

    fn query_rec(&self, node: usize, tl: usize, tr: usize, ql: usize, qr: usize) -> M::Val {
        if node == 0 || qr <= tl || tr <= ql {
            return M::id();
        }
        if ql <= tl && tr <= qr {
            return self.nodes[node].val;
        }
        let mid = tl + (tr - tl) / 2;
        let l = self.query_rec(self.nodes[node].left, tl, mid, ql, qr);
        let r = self.query_rec(self.nodes[node].right, mid, tr, ql, qr);
        M::op(l, r)
    }
}

impl PersistentSegTree<SumMonoid<i64>> {
    /// Returns the 0-indexed `k`-th smallest index in `root_r - root_l` (requires `root_r >= root_l` pointwise).
    pub fn kth_diff(&self, root_l: usize, root_r: usize, mut k: usize) -> usize {
        assert!(self.n > 0);
        let total = self.nodes[root_r].val - self.nodes[root_l].val;
        assert!(total > 0 && (k as i128) < (total as i128));
        let mut u = root_l;
        let mut v = root_r;
        let mut tl = 0;
        let mut tr = self.n;
        while tl + 1 < tr {
            let mid = tl + (tr - tl) / 2;
            let ul = self.nodes[u].left;
            let vl = self.nodes[v].left;
            let left_cnt = self.nodes[vl].val - self.nodes[ul].val;
            debug_assert!(left_cnt >= 0);
            if (k as i128) < (left_cnt as i128) {
                u = ul;
                v = vl;
                tr = mid;
            } else {
                k -= left_cnt as usize;
                u = self.nodes[u].right;
                v = self.nodes[v].right;
                tl = mid;
            }
        }
        tl
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::monoid::KadaneMonoid;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn empty_tree() {
        let (pst, root) = PersistentSegTree::<SumMonoid<i64>>::new(0);
        assert_eq!(pst.query(root, 0, 0), 0);
        let (pst2, root2) = PersistentSegTree::<KadaneMonoid>::from_slice(&[]);
        assert_eq!(pst2.query(root2, 0, 0), KadaneMonoid::id());
    }

    #[test]
    fn persistence_branching_vs_brute() {
        let mut rng = StdRng::seed_from_u64(77);
        for _ in 0..40 {
            let n = rng.gen_range(1..25);
            let init: Vec<i64> = (0..n).map(|_| rng.gen_range(-20..=20)).collect();
            let (mut pst, root0) = PersistentSegTree::<SumMonoid<i64>>::from_slice(&init);
            let mut versions = vec![init];
            let mut roots = vec![root0];

            for _ in 0..60 {
                let ver = rng.gen_range(0..versions.len());
                if rng.gen_bool(0.5) {
                    let mut next = versions[ver].clone();
                    let i = rng.gen_range(0..n);
                    let v = rng.gen_range(-20..=20);
                    let r = if rng.gen_bool(0.5) {
                        next[i] = v;
                        pst.set(roots[ver], i, v)
                    } else {
                        next[i] += v;
                        pst.update(roots[ver], i, v)
                    };
                    versions.push(next);
                    roots.push(r);
                } else {
                    let l = rng.gen_range(0..=n);
                    let r = rng.gen_range(l..=n);
                    let want: i64 = versions[ver][l..r].iter().sum();
                    assert_eq!(pst.query(roots[ver], l, r), want);
                    let i = rng.gen_range(0..n);
                    assert_eq!(pst.get(roots[ver], i), versions[ver][i]);
                }
            }
        }
    }

    #[test]
    fn kth_diff_range_kth_order_vs_brute() {
        let mut rng = StdRng::seed_from_u64(88);
        for _ in 0..40 {
            let m = rng.gen_range(2..25);
            let n = rng.gen_range(1..30);
            let a: Vec<usize> = (0..n).map(|_| rng.gen_range(0..m)).collect();
            let (mut pst, r0) = PersistentSegTree::<SumMonoid<i64>>::new(m);
            let mut roots = vec![r0];
            for &x in &a {
                let nr = pst.update(*roots.last().unwrap(), x, 1);
                roots.push(nr);
            }

            for _ in 0..80 {
                let l = rng.gen_range(0..n);
                let r = rng.gen_range(l + 1..=n);
                let k = rng.gen_range(0..(r - l));
                let mut sub = a[l..r].to_vec();
                sub.sort_unstable();
                assert_eq!(pst.kth_diff(roots[l], roots[r], k), sub[k]);
            }
        }
    }
}
