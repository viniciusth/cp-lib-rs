use crate::library::structures::segment_trees::lazy_segtree::LazySpec;

const KADANE_NEG_INF: i64 = i64::MIN / 4;

/// Maximum non-empty contiguous subarray sum state with segment length for [`LazyAssignKadane`].
/// Leaves must be created with [`KadaneLenVal::single`]; take `best.max(0)` if empty subarrays are allowed.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct KadaneLenVal {
    pub sum: i64,
    pub pref: i64,
    pub suff: i64,
    pub best: i64,
    pub len: i64,
}

impl KadaneLenVal {
    pub fn single(x: i64) -> Self {
        Self {
            sum: x,
            pref: x,
            suff: x,
            best: x,
            len: 1,
        }
    }
}

/// Range assign (`a[i] = c` when `Some(c)`) and range maximum non-empty subarray sum over `i64`.
#[derive(Copy, Clone, Debug, Default)]
pub struct LazyAssignKadane;

impl LazySpec for LazyAssignKadane {
    type Val = KadaneLenVal;
    type Tag = Option<i64>;

    fn id() -> Self::Val {
        KadaneLenVal {
            sum: 0,
            pref: KADANE_NEG_INF,
            suff: KADANE_NEG_INF,
            best: KADANE_NEG_INF,
            len: 0,
        }
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        KadaneLenVal {
            sum: a.sum + b.sum,
            pref: a.pref.max(a.sum + b.pref),
            suff: b.suff.max(b.sum + a.suff),
            best: a.best.max(b.best).max(a.suff + b.pref),
            len: a.len + b.len,
        }
    }

    fn id_tag() -> Self::Tag {
        None
    }

    fn apply(tag: Self::Tag, val: Self::Val) -> Self::Val {
        match tag {
            Some(c) if val.len > 0 => {
                let s = c * val.len;
                let best = if c >= 0 { s } else { c };
                KadaneLenVal {
                    sum: s,
                    pref: best,
                    suff: best,
                    best,
                    len: val.len,
                }
            }
            _ => val,
        }
    }

    fn compose(new: Self::Tag, old: Self::Tag) -> Self::Tag {
        new.or(old)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::lazy_segtree::LazySegTree;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_kadane(a: &[i64]) -> i64 {
        let mut best = i64::MIN;
        for i in 0..a.len() {
            let mut s = 0;
            for j in i..a.len() {
                s += a[j];
                best = best.max(s);
            }
        }
        best
    }

    #[test]
    fn assign_kadane_vs_brute() {
        let mut rng = StdRng::seed_from_u64(55);
        for _ in 0..80 {
            let n = rng.gen_range(1..30);
            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(-40..=40)).collect();
            let init: Vec<KadaneLenVal> =
                brute.iter().map(|&x| KadaneLenVal::single(x)).collect();
            let mut st = LazySegTree::<LazyAssignKadane>::from_slice(&init);

            for _ in 0..80 {
                match rng.gen_range(0..3) {
                    0 => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let c = rng.gen_range(-40..=40);
                        for x in &mut brute[l..r] {
                            *x = c;
                        }
                        st.apply_range(l, r, Some(c));
                    }
                    1 => {
                        let i = rng.gen_range(0..n);
                        let c = rng.gen_range(-40..=40);
                        brute[i] = c;
                        st.set(i, KadaneLenVal::single(c));
                    }
                    _ => {
                        let l = rng.gen_range(0..n);
                        let r = rng.gen_range(l + 1..=n);
                        assert_eq!(st.query(l, r).best, brute_kadane(&brute[l..r]));
                    }
                }
            }
        }
    }

    #[test]
    fn all_negative_assign() {
        let init: Vec<KadaneLenVal> = vec![KadaneLenVal::single(5); 6];
        let mut st = LazySegTree::<LazyAssignKadane>::from_slice(&init);
        st.apply_range(0, 6, Some(-3));
        assert_eq!(st.query(0, 6).best, -3);
        assert_eq!(st.query(1, 5).sum, -12);
    }
}
