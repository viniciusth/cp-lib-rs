use std::marker::PhantomData;

use crate::library::math::ring::Ring;
use crate::library::structures::segment_trees::lazy_segtree::LazySpec;

/// Value for [`LazyAddSum`]; leaves must be created with [`SumVal::single`] (so `len = 1`), since `id()` has `len = 0`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct SumVal<T> {
    pub sum: T,
    pub len: T,
}

impl<T: Ring + Copy> SumVal<T> {
    pub fn single(x: T) -> Self {
        Self {
            sum: x,
            len: T::one(),
        }
    }
}

/// Range add (`a[i] += c`) and range sum over `T: Ring + Copy`.
#[derive(Copy, Clone, Debug, Default)]
pub struct LazyAddSum<T>(PhantomData<T>);

impl<T: Ring + Copy> LazySpec for LazyAddSum<T> {
    type Val = SumVal<T>;
    type Tag = T;

    fn id() -> Self::Val {
        SumVal {
            sum: T::zero(),
            len: T::zero(),
        }
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        SumVal {
            sum: a.sum + b.sum,
            len: a.len + b.len,
        }
    }

    fn id_tag() -> Self::Tag {
        T::zero()
    }

    fn apply(tag: Self::Tag, val: Self::Val) -> Self::Val {
        SumVal {
            sum: val.sum + tag * val.len,
            len: val.len,
        }
    }

    fn compose(new: Self::Tag, old: Self::Tag) -> Self::Tag {
        new + old
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::modular_int::ModInt;
    use crate::library::structures::segment_trees::lazy_segtree::LazySegTree;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn add_sum_vs_brute() {
        let mut rng = StdRng::seed_from_u64(11);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(-50..=50)).collect();
            let init: Vec<SumVal<i64>> = brute.iter().map(|&x| SumVal::single(x)).collect();
            let mut st = LazySegTree::<LazyAddSum<i64>>::from_slice(&init);

            for _ in 0..100 {
                match rng.gen_range(0..4) {
                    0 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let c = rng.gen_range(-50..=50);
                        for x in &mut brute[l..r] {
                            *x += c;
                        }
                        st.apply_range(l, r, c);
                    }
                    1 => {
                        let i = rng.gen_range(0..n);
                        let c = rng.gen_range(-50..=50);
                        brute[i] = c;
                        st.set(i, SumVal::single(c));
                    }
                    2 => {
                        let i = rng.gen_range(0..n);
                        assert_eq!(st.get(i).sum, brute[i]);
                    }
                    _ => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let want: i64 = brute[l..r].iter().sum();
                        assert_eq!(st.query(l, r).sum, want);
                    }
                }
            }
        }
    }

    #[test]
    fn add_sum_modint() {
        type M = ModInt<998_244_353>;
        let init = vec![SumVal::single(M::new(10)); 5];
        let mut st = LazySegTree::<LazyAddSum<M>>::from_slice(&init);
        st.apply_range(1, 4, M::from(-3));
        assert_eq!(st.query(0, 5).sum, M::new(41));
    }
}
