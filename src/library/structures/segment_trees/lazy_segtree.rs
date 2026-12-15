/// Algebraic specification for [`LazySegTree`].
/// `compose(new, old)` applies `new` after `old`; `apply(id_tag(), v) == v`; `apply` distributes over `op`.
pub trait LazySpec {
    type Val: Copy;
    type Tag: Copy + PartialEq;
    fn id() -> Self::Val;
    fn op(a: Self::Val, b: Self::Val) -> Self::Val;
    fn id_tag() -> Self::Tag;
    fn apply(tag: Self::Tag, val: Self::Val) -> Self::Val;
    fn compose(new: Self::Tag, old: Self::Tag) -> Self::Tag;
}

/// Iterative lazy segment tree over a 0-indexed array with half-open `[l, r)` operations.
/// Uses power-of-2 internal size; supports range updates, range queries, and `max_right`/`min_left` in O(log n).
pub struct LazySegTree<S: LazySpec> {
    n: usize,
    size: usize,
    log: usize,
    data: Vec<S::Val>,
    lazy: Vec<S::Tag>,
}

impl<S: LazySpec> Clone for LazySegTree<S> {
    fn clone(&self) -> Self {
        Self {
            n: self.n,
            size: self.size,
            log: self.log,
            data: self.data.clone(),
            lazy: self.lazy.clone(),
        }
    }
}

impl<S: LazySpec> LazySegTree<S> {
    pub fn new(n: usize) -> Self {
        let size = n.next_power_of_two();
        let log = size.trailing_zeros() as usize;
        Self {
            n,
            size,
            log,
            data: vec![S::id(); 2 * size],
            lazy: vec![S::id_tag(); size],
        }
    }

    pub fn from_slice(a: &[S::Val]) -> Self {
        let n = a.len();
        let size = n.next_power_of_two();
        let log = size.trailing_zeros() as usize;
        let mut data = vec![S::id(); 2 * size];
        data[size..size + n].copy_from_slice(a);
        for i in (1..size).rev() {
            data[i] = S::op(data[2 * i], data[2 * i + 1]);
        }
        Self {
            n,
            size,
            log,
            data,
            lazy: vec![S::id_tag(); size],
        }
    }

    fn pull(&mut self, k: usize) {
        self.data[k] = S::op(self.data[2 * k], self.data[2 * k + 1]);
    }

    fn all_apply(&mut self, k: usize, tag: S::Tag) {
        self.data[k] = S::apply(tag, self.data[k]);
        if k < self.size {
            self.lazy[k] = S::compose(tag, self.lazy[k]);
        }
    }

    fn push(&mut self, k: usize) {
        let tag = self.lazy[k];
        if tag != S::id_tag() {
            self.all_apply(2 * k, tag);
            self.all_apply(2 * k + 1, tag);
            self.lazy[k] = S::id_tag();
        }
    }

    /// Sets `a[i] = val`.
    pub fn set(&mut self, i: usize, val: S::Val) {
        assert!(i < self.n);
        let p = i + self.size;
        for k in (1..=self.log).rev() {
            self.push(p >> k);
        }
        self.data[p] = val;
        for k in 1..=self.log {
            self.pull(p >> k);
        }
    }

    pub fn get(&mut self, i: usize) -> S::Val {
        assert!(i < self.n);
        let p = i + self.size;
        for k in (1..=self.log).rev() {
            self.push(p >> k);
        }
        self.data[p]
    }

    /// Applies `tag` to the single element `a[i]`.
    pub fn apply_point(&mut self, i: usize, tag: S::Tag) {
        assert!(i < self.n);
        let p = i + self.size;
        for k in (1..=self.log).rev() {
            self.push(p >> k);
        }
        self.data[p] = S::apply(tag, self.data[p]);
        for k in 1..=self.log {
            self.pull(p >> k);
        }
    }

    /// Applies `tag` over `[l, r)`.
    pub fn apply_range(&mut self, l: usize, r: usize, tag: S::Tag) {
        assert!(l <= r && r <= self.n);
        if l == r {
            return;
        }
        let l = l + self.size;
        let r = r + self.size;
        for k in (1..=self.log).rev() {
            if ((l >> k) << k) != l {
                self.push(l >> k);
            }
            if ((r >> k) << k) != r {
                self.push((r - 1) >> k);
            }
        }
        {
            let mut l2 = l;
            let mut r2 = r;
            while l2 < r2 {
                if l2 & 1 == 1 {
                    self.all_apply(l2, tag);
                    l2 += 1;
                }
                if r2 & 1 == 1 {
                    r2 -= 1;
                    self.all_apply(r2, tag);
                }
                l2 >>= 1;
                r2 >>= 1;
            }
        }
        for k in 1..=self.log {
            if ((l >> k) << k) != l {
                self.pull(l >> k);
            }
            if ((r >> k) << k) != r {
                self.pull((r - 1) >> k);
            }
        }
    }

    /// Queries the monoid product over `[l, r)`.
    pub fn query(&mut self, l: usize, r: usize) -> S::Val {
        assert!(l <= r && r <= self.n);
        if l == r {
            return S::id();
        }
        let mut l = l + self.size;
        let mut r = r + self.size;
        for k in (1..=self.log).rev() {
            if ((l >> k) << k) != l {
                self.push(l >> k);
            }
            if ((r >> k) << k) != r {
                self.push((r - 1) >> k);
            }
        }
        let mut sml = S::id();
        let mut smr = S::id();
        while l < r {
            if l & 1 == 1 {
                sml = S::op(sml, self.data[l]);
                l += 1;
            }
            if r & 1 == 1 {
                r -= 1;
                smr = S::op(self.data[r], smr);
            }
            l >>= 1;
            r >>= 1;
        }
        S::op(sml, smr)
    }

    pub fn all_prod(&self) -> S::Val {
        self.data[1]
    }

    /// Returns max `r >= l` where `pred(query(l, r))` holds; requires `pred` monotone and `pred(S::id()) == true`.
    pub fn max_right<F>(&mut self, mut l: usize, mut pred: F) -> usize
    where
        F: FnMut(S::Val) -> bool,
    {
        assert!(l <= self.n);
        assert!(pred(S::id()));
        if l == self.n {
            return self.n;
        }
        l += self.size;
        for k in (1..=self.log).rev() {
            self.push(l >> k);
        }
        let mut sm = S::id();
        loop {
            while l & 1 == 0 {
                l >>= 1;
            }
            if !pred(S::op(sm, self.data[l])) {
                while l < self.size {
                    self.push(l);
                    l <<= 1;
                    let cand = S::op(sm, self.data[l]);
                    if pred(cand) {
                        sm = cand;
                        l += 1;
                    }
                }
                return l - self.size;
            }
            sm = S::op(sm, self.data[l]);
            l += 1;
            if (l & l.wrapping_neg()) == l {
                break;
            }
        }
        self.n
    }

    /// Returns min `l <= r` where `pred(query(l, r))` holds; requires `pred` monotone and `pred(S::id()) == true`.
    pub fn min_left<F>(&mut self, mut r: usize, mut pred: F) -> usize
    where
        F: FnMut(S::Val) -> bool,
    {
        assert!(r <= self.n);
        assert!(pred(S::id()));
        if r == 0 {
            return 0;
        }
        r += self.size;
        for k in (1..=self.log).rev() {
            self.push((r - 1) >> k);
        }
        let mut sm = S::id();
        loop {
            r -= 1;
            while r > 1 && (r & 1 == 1) {
                r >>= 1;
            }
            if !pred(S::op(self.data[r], sm)) {
                while r < self.size {
                    self.push(r);
                    r = 2 * r + 1;
                    let cand = S::op(self.data[r], sm);
                    if pred(cand) {
                        sm = cand;
                        r -= 1;
                    }
                }
                return r + 1 - self.size;
            }
            sm = S::op(self.data[r], sm);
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
    use crate::library::structures::segment_trees::lazy_add_sum::{LazyAddSum, SumVal};
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn empty_and_single() {
        let mut st = LazySegTree::<LazyAddSum<i64>>::new(0);
        assert_eq!(st.all_prod().sum, 0);
        assert_eq!(st.query(0, 0).sum, 0);
        assert_eq!(st.max_right(0, |_| true), 0);
        assert_eq!(st.min_left(0, |_| true), 0);

        let mut one = LazySegTree::<LazyAddSum<i64>>::from_slice(&[SumVal::single(10)]);
        one.apply_range(0, 1, 5);
        assert_eq!(one.get(0).sum, 15);
        one.apply_point(0, -3);
        assert_eq!(one.all_prod().sum, 12);
    }

    #[test]
    fn max_right_min_left_with_lazy_tags() {
        let mut rng = StdRng::seed_from_u64(303);
        for _ in 0..60 {
            let n = rng.gen_range(1..30);
            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(0..15)).collect();
            let init: Vec<SumVal<i64>> = brute.iter().map(|&x| SumVal::single(x)).collect();
            let mut st = LazySegTree::<LazyAddSum<i64>>::from_slice(&init);

            for _ in 0..80 {
                match rng.gen_range(0..5) {
                    0 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let d = rng.gen_range(0..10);
                        for v in &mut brute[l..r] {
                            *v += d;
                        }
                        st.apply_range(l, r, d);
                    }
                    1 => {
                        let i = rng.gen_range(0..n);
                        let v = rng.gen_range(0..20);
                        brute[i] = v;
                        st.set(i, SumVal::single(v));
                    }
                    2 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let want: i64 = brute[l..r].iter().sum();
                        assert_eq!(st.query(l, r).sum, want);
                    }
                    3 => {
                        let l = rng.gen_range(0..=n);
                        let limit = rng.gen_range(0..200);
                        let got = st.max_right(l, |v| v.sum <= limit);
                        let mut want = l;
                        let mut s = 0;
                        while want < n && s + brute[want] <= limit {
                            s += brute[want];
                            want += 1;
                        }
                        assert_eq!(got, want);
                    }
                    _ => {
                        let r = rng.gen_range(0..=n);
                        let limit = rng.gen_range(0..200);
                        let got = st.min_left(r, |v| v.sum <= limit);
                        let mut want = r;
                        let mut s = 0;
                        while want > 0 && s + brute[want - 1] <= limit {
                            want -= 1;
                            s += brute[want];
                        }
                        assert_eq!(got, want);
                    }
                }
            }
        }
    }
}
