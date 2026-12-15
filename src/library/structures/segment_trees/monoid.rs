use std::marker::PhantomData;
use std::ops::Add;

/// Associative binary operation with an identity element.
pub trait Monoid {
    type Val: Copy;
    fn id() -> Self::Val;
    fn op(a: Self::Val, b: Self::Val) -> Self::Val;
}

/// Bounds used by [`MinMonoid`] and [`MaxMonoid`] for identity elements.
pub trait Bounded {
    const MIN: Self;
    const MAX: Self;
}

macro_rules! impl_bounded {
    ($($t:ty),*) => {
        $(
            impl Bounded for $t {
                const MIN: Self = <$t>::MIN;
                const MAX: Self = <$t>::MAX;
            }
        )*
    };
}

impl_bounded!(i32, i64, i128, isize, u32, u64, u128, usize);

/// Sum monoid over `T`; identity is `T::default()`.
#[derive(Copy, Clone, Debug, Default)]
pub struct SumMonoid<T>(PhantomData<T>);

impl<T: Copy + Default + Add<Output = T>> Monoid for SumMonoid<T> {
    type Val = T;

    fn id() -> Self::Val {
        T::default()
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        a + b
    }
}

/// Range-minimum monoid over `T`; identity is `T::MAX`.
#[derive(Copy, Clone, Debug, Default)]
pub struct MinMonoid<T>(PhantomData<T>);

impl<T: Copy + Ord + Bounded> Monoid for MinMonoid<T> {
    type Val = T;

    fn id() -> Self::Val {
        T::MAX
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        a.min(b)
    }
}

/// Range-maximum monoid over `T`; identity is `T::MIN`.
#[derive(Copy, Clone, Debug, Default)]
pub struct MaxMonoid<T>(PhantomData<T>);

impl<T: Copy + Ord + Bounded> Monoid for MaxMonoid<T> {
    type Val = T;

    fn id() -> Self::Val {
        T::MIN
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        a.max(b)
    }
}

pub type MinI64 = MinMonoid<i64>;
pub type MaxI64 = MaxMonoid<i64>;

const KADANE_NEG_INF: i64 = i64::MIN / 4;

/// Maximum non-empty contiguous subarray sum state.
/// Take `best.max(0)` if an empty subarray is allowed.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct KadaneVal {
    pub sum: i64,
    pub pref: i64,
    pub suff: i64,
    pub best: i64,
}

impl KadaneVal {
    /// Leaf value for a single element `x`.
    pub fn single(x: i64) -> Self {
        Self {
            sum: x,
            pref: x,
            suff: x,
            best: x,
        }
    }
}

/// Non-empty maximum contiguous subarray sum monoid.
/// `id()` is the empty-range identity (`pref = suff = best = i64::MIN / 4`); sums must stay well within `i64::MIN / 4..=i64::MAX / 4`.
#[derive(Copy, Clone, Debug, Default)]
pub struct KadaneMonoid;

impl Monoid for KadaneMonoid {
    type Val = KadaneVal;

    fn id() -> Self::Val {
        KadaneVal {
            sum: 0,
            pref: KADANE_NEG_INF,
            suff: KADANE_NEG_INF,
            best: KADANE_NEG_INF,
        }
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        KadaneVal {
            sum: a.sum + b.sum,
            pref: a.pref.max(a.sum + b.pref),
            suff: b.suff.max(b.sum + a.suff),
            best: a.best.max(b.best).max(a.suff + b.pref),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn basic_monoid_identities() {
        assert_eq!(SumMonoid::<i64>::id(), 0);
        assert_eq!(SumMonoid::<i64>::op(3, 4), 7);
        assert_eq!(MinI64::op(MinI64::id(), -5), -5);
        assert_eq!(MaxI64::op(MaxI64::id(), -5), -5);

        let id = KadaneMonoid::id();
        let neg = KadaneVal::single(-7);
        assert_eq!(KadaneMonoid::op(id, neg), neg);
        assert_eq!(KadaneMonoid::op(neg, id), neg);
        assert_eq!(KadaneMonoid::op(id, id), id);
    }

    #[test]
    fn kadane_associativity_and_vs_brute() {
        let mut rng = StdRng::seed_from_u64(42);
        for _ in 0..200 {
            let n = rng.gen_range(1..30);
            let a: Vec<i64> = (0..n).map(|_| rng.gen_range(-50..=50)).collect();
            let mut acc = KadaneMonoid::id();
            for &x in &a {
                acc = KadaneMonoid::op(acc, KadaneVal::single(x));
            }
            let mut want = i64::MIN;
            for l in 0..n {
                let mut cur = 0;
                for r in l..n {
                    cur += a[r];
                    want = want.max(cur);
                }
            }
            assert_eq!(acc.best, want);

            if n >= 3 {
                let x = KadaneVal::single(a[0]);
                let y = KadaneVal::single(a[1]);
                let z = KadaneVal::single(a[2]);
                assert_eq!(
                    KadaneMonoid::op(KadaneMonoid::op(x, y), z),
                    KadaneMonoid::op(x, KadaneMonoid::op(y, z))
                );
            }
        }
    }
}
