use crate::library::structures::segment_trees::monoid::Monoid;

#[derive(Copy, Clone)]
struct Node<V> {
    val: V,
    left: usize,
    right: usize,
}

/// Arena-allocated sparse segment tree over `i64` half-open range `[lo, hi)`.
/// Supports point assignment/update and range query in O(log(hi - lo)) time and memory per update.
pub struct DynamicSegTree<M: Monoid> {
    lo: i64,
    hi: i64,
    nodes: Vec<Node<M::Val>>,
}

impl<M: Monoid> Clone for DynamicSegTree<M> {
    fn clone(&self) -> Self {
        Self {
            lo: self.lo,
            hi: self.hi,
            nodes: self.nodes.clone(),
        }
    }
}

impl<M: Monoid> DynamicSegTree<M> {
    pub fn new(lo: i64, hi: i64) -> Self {
        assert!(lo <= hi);
        let initial_len = if lo == hi { 1 } else { 2 };
        Self {
            lo,
            hi,
            nodes: vec![
                Node {
                    val: M::id(),
                    left: 0,
                    right: 0,
                };
                initial_len
            ],
        }
    }

    fn alloc(&mut self) -> usize {
        let id = self.nodes.len();
        self.nodes.push(Node {
            val: M::id(),
            left: 0,
            right: 0,
        });
        id
    }

    fn midpoint(tl: i64, tr: i64) -> i64 {
        (tl & tr) + ((tl ^ tr) >> 1)
    }

    /// Sets `a[idx] = val`.
    pub fn set(&mut self, idx: i64, val: M::Val) {
        assert!(self.lo <= idx && idx < self.hi);
        self.modify_rec(1, self.lo, self.hi, idx, val, true);
    }

    /// Updates `a[idx] = M::op(a[idx], val)`.
    pub fn update(&mut self, idx: i64, val: M::Val) {
        assert!(self.lo <= idx && idx < self.hi);
        self.modify_rec(1, self.lo, self.hi, idx, val, false);
    }

    fn modify_rec(
        &mut self,
        node: usize,
        tl: i64,
        tr: i64,
        idx: i64,
        val: M::Val,
        is_set: bool,
    ) {
        if tl + 1 == tr {
            self.nodes[node].val = if is_set {
                val
            } else {
                M::op(self.nodes[node].val, val)
            };
            return;
        }
        let mid = Self::midpoint(tl, tr);
        if idx < mid {
            let mut left = self.nodes[node].left;
            if left == 0 {
                left = self.alloc();
                self.nodes[node].left = left;
            }
            self.modify_rec(left, tl, mid, idx, val, is_set);
        } else {
            let mut right = self.nodes[node].right;
            if right == 0 {
                right = self.alloc();
                self.nodes[node].right = right;
            }
            self.modify_rec(right, mid, tr, idx, val, is_set);
        }
        let l = self.nodes[node].left;
        let r = self.nodes[node].right;
        self.nodes[node].val = M::op(self.nodes[l].val, self.nodes[r].val);
    }

    pub fn get(&self, idx: i64) -> M::Val {
        assert!(self.lo <= idx && idx < self.hi);
        let mut node = 1;
        let mut tl = self.lo;
        let mut tr = self.hi;
        while node != 0 && tl + 1 < tr {
            let mid = Self::midpoint(tl, tr);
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

    /// Queries the monoid product over `[l, r)`.
    pub fn query(&self, l: i64, r: i64) -> M::Val {
        assert!(self.lo <= l && l <= r && r <= self.hi);
        if l == r || self.lo == self.hi {
            return M::id();
        }
        self.query_rec(1, self.lo, self.hi, l, r)
    }

    fn query_rec(&self, node: usize, tl: i64, tr: i64, ql: i64, qr: i64) -> M::Val {
        if node == 0 || qr <= tl || tr <= ql {
            return M::id();
        }
        if ql <= tl && tr <= qr {
            return self.nodes[node].val;
        }
        let mid = Self::midpoint(tl, tr);
        let l = self.query_rec(self.nodes[node].left, tl, mid, ql, qr);
        let r = self.query_rec(self.nodes[node].right, mid, tr, ql, qr);
        M::op(l, r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::monoid::{MaxI64, SumMonoid};
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::BTreeMap;

    #[test]
    fn sparse_large_and_negative_coords() {
        let mut st = DynamicSegTree::<SumMonoid<i64>>::new(-1_000_000_000, 1_000_000_001);
        st.set(-999_999_999, 7);
        st.update(1_000_000_000, 11);
        st.update(-999_999_999, 3);
        assert_eq!(st.get(-999_999_999), 10);
        assert_eq!(st.get(0), 0);
        assert_eq!(st.query(-1_000_000_000, 1_000_000_001), 21);
        assert_eq!(st.query(-999_999_998, 1_000_000_000), 0);
    }

    #[test]
    fn empty_domain() {
        let st = DynamicSegTree::<SumMonoid<i64>>::new(5, 5);
        assert_eq!(st.query(5, 5), 0);
    }

    #[test]
    fn random_vs_btree_map() {
        let mut rng = StdRng::seed_from_u64(66);
        let (lo, hi) = (-50_000, 50_000);
        for _ in 0..40 {
            let mut map = BTreeMap::new();
            let mut st_sum = DynamicSegTree::<SumMonoid<i64>>::new(lo, hi);
            let mut st_max = DynamicSegTree::<MaxI64>::new(lo, hi);

            for _ in 0..120 {
                match rng.gen_range(0..4) {
                    0 => {
                        let i = rng.gen_range(lo..hi);
                        let v = rng.gen_range(-100..=100);
                        map.insert(i, v);
                        st_sum.set(i, v);
                        st_max.set(i, v);
                    }
                    1 => {
                        let i = rng.gen_range(lo..hi);
                        let v = rng.gen_range(-100..=100);
                        let entry = map.entry(i).or_insert(0);
                        *entry += v;
                        st_sum.update(i, v);
                        st_max.set(i, *entry);
                    }
                    2 => {
                        let i = rng.gen_range(lo..hi);
                        assert_eq!(st_sum.get(i), *map.get(&i).unwrap_or(&0));
                    }
                    _ => {
                        let a = rng.gen_range(lo..=hi);
                        let b = rng.gen_range(lo..=hi);
                        let (l, r) = (a.min(b), a.max(b));
                        let want_sum: i64 = map.range(l..r).map(|(_, &v)| v).sum();
                        let want_max = map.range(l..r).map(|(_, &v)| v).max().unwrap_or(i64::MIN);
                        assert_eq!(st_sum.query(l, r), want_sum);
                        assert_eq!(st_max.query(l, r), want_max);
                    }
                }
            }
        }
    }
}
