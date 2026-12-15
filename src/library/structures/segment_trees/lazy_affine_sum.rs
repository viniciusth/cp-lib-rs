use std::marker::PhantomData;

use crate::library::math::ring::Ring;
use crate::library::structures::segment_trees::lazy_segtree::LazySpec;

/// Value for [`LazyAffineSum`]; leaves must be created with [`AffineSumVal::single`] (`len = 1`).
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct AffineSumVal<T> {
    pub sum: T,
    pub len: T,
}

impl<T: Ring + Copy> AffineSumVal<T> {
    pub fn single(x: T) -> Self {
        Self {
            sum: x,
            len: T::one(),
        }
    }
}

/// Range affine transform (`x := mul * x + add` via tag `(mul, add)`) and range sum over `T: Ring + Copy`.
#[derive(Copy, Clone, Debug, Default)]
pub struct LazyAffineSum<T>(PhantomData<T>);

impl<T: Ring + Copy> LazySpec for LazyAffineSum<T> {
    type Val = AffineSumVal<T>;
    type Tag = (T, T);

    fn id() -> Self::Val {
        AffineSumVal {
            sum: T::zero(),
            len: T::zero(),
        }
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        AffineSumVal {
            sum: a.sum + b.sum,
            len: a.len + b.len,
        }
    }

    fn id_tag() -> Self::Tag {
        (T::one(), T::zero())
    }

    fn apply((mul, add): Self::Tag, val: Self::Val) -> Self::Val {
        AffineSumVal {
            sum: mul * val.sum + add * val.len,
            len: val.len,
        }
    }

    fn compose((new_mul, new_add): Self::Tag, (old_mul, old_add): Self::Tag) -> Self::Tag {
        (new_mul * old_mul, new_mul * old_add + new_add)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::modular_int::ModInt;
    use crate::library::structures::segment_trees::lazy_segtree::LazySegTree;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn affine_sum_modint_vs_brute() {
        type M = ModInt<998_244_353>;
        let mut rng = StdRng::seed_from_u64(44);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let mut brute: Vec<M> = (0..n).map(|_| M::new(rng.gen_range(0..1000))).collect();
            let init: Vec<AffineSumVal<M>> =
                brute.iter().map(|&x| AffineSumVal::single(x)).collect();
            let mut st = LazySegTree::<LazyAffineSum<M>>::from_slice(&init);

            for _ in 0..100 {
                match rng.gen_range(0..4) {
                    0 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let mul = M::new(rng.gen_range(0..1000));
                        let add = M::new(rng.gen_range(0..1000));
                        for x in &mut brute[l..r] {
                            *x = mul * *x + add;
                        }
                        st.apply_range(l, r, (mul, add));
                    }
                    1 => {
                        let i = rng.gen_range(0..n);
                        let c = M::new(rng.gen_range(0..1000));
                        brute[i] = c;
                        st.set(i, AffineSumVal::single(c));
                    }
                    2 => {
                        let i = rng.gen_range(0..n);
                        assert_eq!(st.get(i).sum, brute[i]);
                    }
                    _ => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let want: M = brute[l..r].iter().copied().sum();
                        assert_eq!(st.query(l, r).sum, want);
                    }
                }
            }
        }
    }
}
