use crate::library::structures::segment_trees::monoid::Monoid;

/// Bottom-up iterative segment tree over a 0-indexed array with half-open `[l, r)` queries.
/// Supports point assignment/update and binary search (`max_right`, `min_left`) in O(log n).
pub struct SegTree<M: Monoid> {
    n: usize,
    size: usize,
    data: Vec<M::Val>,
}

impl<M: Monoid> Clone for SegTree<M> {
    fn clone(&self) -> Self {
        Self {
            n: self.n,
            size: self.size,
            data: self.data.clone(),
        }
    }
}

impl<M: Monoid> SegTree<M> {
    pub fn new(n: usize) -> Self {
        let size = n.next_power_of_two();
        Self {
            n,
            size,
            data: vec![M::id(); 2 * size],
        }
    }

    pub fn from_slice(a: &[M::Val]) -> Self {
        let n = a.len();
        let size = n.next_power_of_two();
        let mut data = vec![M::id(); 2 * size];
        data[size..size + n].copy_from_slice(a);
        for i in (1..size).rev() {
            data[i] = M::op(data[2 * i], data[2 * i + 1]);
        }
        Self { n, size, data }
    }

    /// Sets `a[i] = val`.
    pub fn set(&mut self, i: usize, val: M::Val) {
        assert!(i < self.n);
        let mut p = i + self.size;
        self.data[p] = val;
        while p > 1 {
            p >>= 1;
            self.data[p] = M::op(self.data[2 * p], self.data[2 * p + 1]);
        }
    }

    /// Updates `a[i] = M::op(a[i], val)`.
    pub fn update(&mut self, i: usize, val: M::Val) {
        assert!(i < self.n);
        let mut p = i + self.size;
        self.data[p] = M::op(self.data[p], val);
        while p > 1 {
            p >>= 1;
            self.data[p] = M::op(self.data[2 * p], self.data[2 * p + 1]);
        }
    }

    pub fn get(&self, i: usize) -> M::Val {
        assert!(i < self.n);
        self.data[i + self.size]
    }

    /// Queries the monoid product over `[l, r)`.
    pub fn query(&self, l: usize, r: usize) -> M::Val {
        assert!(l <= r && r <= self.n);
        let mut sml = M::id();
        let mut smr = M::id();
        let mut l = l + self.size;
        let mut r = r + self.size;
        while l < r {
            if l & 1 == 1 {
                sml = M::op(sml, self.data[l]);
                l += 1;
            }
            if r & 1 == 1 {
                r -= 1;
                smr = M::op(self.data[r], smr);
            }
            l >>= 1;
            r >>= 1;
        }
        M::op(sml, smr)
    }

    pub fn all_prod(&self) -> M::Val {
        self.data[1]
    }

    /// Returns max `r >= l` where `pred(query(l, r))` holds; requires `pred` monotone and `pred(M::id()) == true`.
    pub fn max_right<F>(&self, mut l: usize, mut pred: F) -> usize
    where
        F: FnMut(M::Val) -> bool,
    {
        assert!(l <= self.n);
        assert!(pred(M::id()));
        if l == self.n {
            return self.n;
        }
        l += self.size;
        let mut sm = M::id();
        loop {
            while l & 1 == 0 {
                l >>= 1;
            }
            if !pred(M::op(sm, self.data[l])) {
                while l < self.size {
                    l <<= 1;
                    let cand = M::op(sm, self.data[l]);
                    if pred(cand) {
                        sm = cand;
                        l += 1;
                    }
                }
                return l - self.size;
            }
            sm = M::op(sm, self.data[l]);
            l += 1;
            if (l & l.wrapping_neg()) == l {
                break;
            }
        }
        self.n
    }

    /// Returns min `l <= r` where `pred(query(l, r))` holds; requires `pred` monotone and `pred(M::id()) == true`.
    pub fn min_left<F>(&self, mut r: usize, mut pred: F) -> usize
    where
        F: FnMut(M::Val) -> bool,
    {
        assert!(r <= self.n);
        assert!(pred(M::id()));
        if r == 0 {
            return 0;
        }
        r += self.size;
        let mut sm = M::id();
        loop {
            r -= 1;
            while r > 1 && (r & 1 == 1) {
                r >>= 1;
            }
            if !pred(M::op(self.data[r], sm)) {
                while r < self.size {
                    r = 2 * r + 1;
                    let cand = M::op(self.data[r], sm);
                    if pred(cand) {
                        sm = cand;
                        r -= 1;
                    }
                }
                return r + 1 - self.size;
            }
            sm = M::op(self.data[r], sm);
            if (r & r.wrapping_neg()) == r {
                break;
            }
        }
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::monoid::{
        KadaneMonoid, KadaneVal, MaxI64, SumMonoid,
    };
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn empty_and_single() {
        let st = SegTree::<SumMonoid<i64>>::new(0);
        assert_eq!(st.all_prod(), 0);
        assert_eq!(st.query(0, 0), 0);
        assert_eq!(st.max_right(0, |_| true), 0);
        assert_eq!(st.min_left(0, |_| true), 0);

        let mut one = SegTree::<SumMonoid<i64>>::from_slice(&[5]);
        assert_eq!(one.all_prod(), 5);
        assert_eq!(one.max_right(0, |s| s <= 4), 0);
        assert_eq!(one.max_right(0, |s| s <= 5), 1);
        assert_eq!(one.min_left(1, |s| s <= 4), 1);
        assert_eq!(one.min_left(1, |s| s <= 5), 0);
        one.update(0, 3);
        assert_eq!(one.get(0), 8);
    }

    #[test]
    fn random_ops_and_binary_search_vs_brute() {
        let mut rng = StdRng::seed_from_u64(101);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(0..20)).collect();
            let mut st = SegTree::<SumMonoid<i64>>::from_slice(&brute);
            let mut st_max = SegTree::<MaxI64>::from_slice(&brute);

            for _ in 0..100 {
                match rng.gen_range(0..5) {
                    0 => {
                        let i = rng.gen_range(0..n);
                        let v = rng.gen_range(0..20);
                        brute[i] = v;
                        st.set(i, v);
                        st_max.set(i, v);
                    }
                    1 => {
                        let i = rng.gen_range(0..n);
                        let v = rng.gen_range(0..10);
                        brute[i] += v;
                        st.update(i, v);
                        st_max.set(i, brute[i]);
                    }
                    2 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let want_sum: i64 = brute[l..r].iter().sum();
                        let want_max = brute[l..r].iter().copied().max().unwrap_or(i64::MIN);
                        assert_eq!(st.query(l, r), want_sum);
                        assert_eq!(st_max.query(l, r), want_max);
                        assert_eq!(st.all_prod(), brute.iter().sum());
                    }
                    3 => {
                        let l = rng.gen_range(0..=n);
                        let limit = rng.gen_range(0..120);
                        let got = st.max_right(l, |s| s <= limit);
                        let mut want = l;
                        let mut cur = 0;
                        while want < n && cur + brute[want] <= limit {
                            cur += brute[want];
                            want += 1;
                        }
                        assert_eq!(got, want);
                    }
                    _ => {
                        let r = rng.gen_range(0..=n);
                        let limit = rng.gen_range(0..120);
                        let got = st.min_left(r, |s| s <= limit);
                        let mut want = r;
                        let mut cur = 0;
                        while want > 0 && cur + brute[want - 1] <= limit {
                            want -= 1;
                            cur += brute[want];
                        }
                        assert_eq!(got, want);
                    }
                }
            }
        }
    }

    #[test]
    fn non_commutative_kadane_order() {
        let mut rng = StdRng::seed_from_u64(202);
        let n = 25;
        let mut a: Vec<i64> = (0..n).map(|_| rng.gen_range(-30..=30)).collect();
        let init: Vec<KadaneVal> = a.iter().map(|&x| KadaneVal::single(x)).collect();
        let mut st = SegTree::<KadaneMonoid>::from_slice(&init);
        for _ in 0..80 {
            if rng.gen_bool(0.4) {
                let i = rng.gen_range(0..n);
                let v = rng.gen_range(-30..=30);
                a[i] = v;
                st.set(i, KadaneVal::single(v));
            } else {
                let l = rng.gen_range(0..n);
                let r = rng.gen_range(l + 1..=n);
                let mut want = i64::MIN;
                for i in l..r {
                    let mut s = 0;
                    for j in i..r {
                        s += a[j];
                        want = want.max(s);
                    }
                }
                assert_eq!(st.query(l, r).best, want);
            }
        }
    }
}
