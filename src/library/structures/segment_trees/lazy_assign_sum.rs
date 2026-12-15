use std::marker::PhantomData;

use crate::library::math::ring::Ring;
use crate::library::structures::segment_trees::lazy_segtree::LazySpec;

/// Value for [`LazyAssignSum`]; leaves must be created with [`AssignSumVal::single`] (`len = 1`).
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct AssignSumVal<T> {
    pub sum: T,
    pub len: T,
}

impl<T: Ring + Copy> AssignSumVal<T> {
    pub fn single(x: T) -> Self {
        Self {
            sum: x,
            len: T::one(),
        }
    }
}

/// Range assign (`a[i] = c` when `Some(c)`) and range sum over `T: Ring + Copy`.
#[derive(Copy, Clone, Debug, Default)]
pub struct LazyAssignSum<T>(PhantomData<T>);

impl<T: Ring + Copy> LazySpec for LazyAssignSum<T> {
    type Val = AssignSumVal<T>;
    type Tag = Option<T>;

    fn id() -> Self::Val {
        AssignSumVal {
            sum: T::zero(),
            len: T::zero(),
        }
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        AssignSumVal {
            sum: a.sum + b.sum,
            len: a.len + b.len,
        }
    }

    fn id_tag() -> Self::Tag {
        None
    }

    fn apply(tag: Self::Tag, val: Self::Val) -> Self::Val {
        match tag {
            Some(c) => AssignSumVal {
                sum: c * val.len,
                len: val.len,
            },
            None => val,
        }
    }

    fn compose(new: Self::Tag, old: Self::Tag) -> Self::Tag {
        new.or(old)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::modular_int::ModInt;
    use crate::library::structures::segment_trees::lazy_segtree::LazySegTree;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn assign_sum_vs_brute() {
        let mut rng = StdRng::seed_from_u64(33);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(-50..=50)).collect();
            let init: Vec<AssignSumVal<i64>> =
                brute.iter().map(|&x| AssignSumVal::single(x)).collect();
            let mut st = LazySegTree::<LazyAssignSum<i64>>::from_slice(&init);

            for _ in 0..100 {
                match rng.gen_range(0..4) {
                    0 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let c = rng.gen_range(-50..=50);
                        for x in &mut brute[l..r] {
                            *x = c;
                        }
                        st.apply_range(l, r, Some(c));
                    }
                    1 => {
                        let i = rng.gen_range(0..n);
                        let c = rng.gen_range(-50..=50);
                        brute[i] = c;
                        st.set(i, AssignSumVal::single(c));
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
    fn assign_sum_zero_overwrite() {
        type M = ModInt<1_000_000_007>;
        let init: Vec<AssignSumVal<M>> = (1..=4).map(|x| AssignSumVal::single(M::new(x))).collect();
        let mut st = LazySegTree::<LazyAssignSum<M>>::from_slice(&init);
        st.apply_range(1, 3, Some(M::new(0)));
        assert_eq!(st.query(0, 4).sum, M::new(5));
    }
}
