use crate::library::structures::segment_trees::lazy_segtree::LazySpec;

/// Minimum and maximum value pair for [`LazyAddMinMax`].
/// `id()` uses `(i64::MAX, i64::MIN)`; initialize leaves via [`MinMaxVal::single`].
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct MinMaxVal {
    pub min: i64,
    pub max: i64,
}

impl MinMaxVal {
    pub fn single(x: i64) -> Self {
        Self { min: x, max: x }
    }
}

/// Range add (`a[i] += c`) and range `(min, max)` over `i64`.
#[derive(Copy, Clone, Debug, Default)]
pub struct LazyAddMinMax;

impl LazySpec for LazyAddMinMax {
    type Val = MinMaxVal;
    type Tag = i64;

    fn id() -> Self::Val {
        MinMaxVal {
            min: i64::MAX,
            max: i64::MIN,
        }
    }

    fn op(a: Self::Val, b: Self::Val) -> Self::Val {
        MinMaxVal {
            min: a.min.min(b.min),
            max: a.max.max(b.max),
        }
    }

    fn id_tag() -> Self::Tag {
        0
    }

    fn apply(tag: Self::Tag, val: Self::Val) -> Self::Val {
        if val.min > val.max {
            val
        } else {
            MinMaxVal {
                min: val.min + tag,
                max: val.max + tag,
            }
        }
    }

    fn compose(new: Self::Tag, old: Self::Tag) -> Self::Tag {
        new + old
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::lazy_segtree::LazySegTree;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn add_minmax_vs_brute() {
        let mut rng = StdRng::seed_from_u64(22);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(-100..=100)).collect();
            let init: Vec<MinMaxVal> = brute.iter().map(|&x| MinMaxVal::single(x)).collect();
            let mut st = LazySegTree::<LazyAddMinMax>::from_slice(&init);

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
                        let c = rng.gen_range(-100..=100);
                        brute[i] = c;
                        st.set(i, MinMaxVal::single(c));
                    }
                    2 => {
                        let i = rng.gen_range(0..n);
                        assert_eq!(st.get(i), MinMaxVal::single(brute[i]));
                    }
                    _ => {
                        let l = rng.gen_range(0..=n);
                        let r = rng.gen_range(l..=n);
                        let got = st.query(l, r);
                        if l == r {
                            assert_eq!(got, LazyAddMinMax::id());
                        } else {
                            let want_min = brute[l..r].iter().copied().min().unwrap();
                            let want_max = brute[l..r].iter().copied().max().unwrap();
                            assert_eq!(
                                got,
                                MinMaxVal {
                                    min: want_min,
                                    max: want_max
                                }
                            );
                        }
                    }
                }
            }
        }
    }
}
