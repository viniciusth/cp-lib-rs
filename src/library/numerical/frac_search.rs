use crate::library::math::fraction::Fraction;

/// Stern-Brocot binary search returning adjacent `(lo, hi)` with denominators `<= max_den`
/// such that `pred(lo) == true` and `pred(hi) == false` in O(log(max_den + ans)) predicate calls.
///
/// Requires `max_den >= 1`, `pred` monotone (`true` then `false`) on `[0/1, 1/0)` with `pred(0/1) == true`,
/// and `pred(k/1) == false` for some `k <= i64::MAX`.
pub fn frac_binary_search(
    max_den: i64,
    mut pred: impl FnMut(Fraction<i64>) -> bool,
) -> (Fraction<i64>, Fraction<i64>) {
    assert!(max_den >= 1, "max_den must be >= 1");
    assert!(pred(Fraction::new(0, 1)), "pred(0/1) must be true");

    let (mut a, mut b) = (0i128, 1i128);
    let (mut c, mut d) = (1i128, 0i128);
    let max_d = max_den as i128;

    while b + d <= max_d {
        let med = Fraction::new((a + c) as i64, (b + d) as i64);
        let go_right = pred(med);
        let max_k = if go_right {
            let k_num = (i64::MAX as i128 - a) / c;
            if d == 0 {
                k_num
            } else {
                k_num.min((max_d - b) / d)
            }
        } else {
            let k_den = (max_d - d) / b;
            if a == 0 {
                k_den
            } else {
                k_den.min((i64::MAX as i128 - c) / a)
            }
        };

        let mut check = |k: i128| {
            let (num, den) = if go_right {
                (a + k * c, b + k * d)
            } else {
                (c + k * a, d + k * b)
            };
            let f = Fraction::new(num as i64, den as i64);
            if go_right {
                pred(f)
            } else {
                !pred(f)
            }
        };

        let mut step = 1i128;
        while step * 2 <= max_k && check(step * 2) {
            step *= 2;
        }
        let mut l = step;
        let mut r = (step * 2 - 1).min(max_k);
        while l < r {
            let mid = l + (r - l + 1) / 2;
            if check(mid) {
                l = mid;
            } else {
                r = mid - 1;
            }
        }
        if go_right {
            a += l * c;
            b += l * d;
        } else {
            c += l * a;
            d += l * b;
        }
    }

    (
        Fraction::new(a as i64, b as i64),
        Fraction::new(c as i64, d as i64),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn farey_and_irrational_approx() {
        // <= 1/2 with max_den = 6 -> (1/2, 3/5)
        let (lo, hi) = frac_binary_search(6, |f| f <= Fraction::new(1, 2));
        assert_eq!((lo, hi), (Fraction::new(1, 2), Fraction::new(3, 5)));

        // < 1/2 with max_den = 6 -> (2/5, 1/2)
        let (lo, hi) = frac_binary_search(6, |f| f < Fraction::new(1, 2));
        assert_eq!((lo, hi), (Fraction::new(2, 5), Fraction::new(1, 2)));

        // > 1 integers: <= 7/3 with max_den = 5 -> (7/3, 12/5)
        let (lo, hi) = frac_binary_search(5, |f| f <= Fraction::new(7, 3));
        assert_eq!((lo, hi), (Fraction::new(7, 3), Fraction::new(12, 5)));

        // max_den = 1
        let (lo, hi) = frac_binary_search(1, |f| f <= Fraction::new(5, 2));
        assert_eq!((lo, hi), (Fraction::new(2, 1), Fraction::new(3, 1)));

        // sqrt(2) approximation with max_den = 1000
        let (lo, hi) = frac_binary_search(1000, |f| {
            (f.num as i128) * (f.num as i128) <= 2 * (f.den as i128) * (f.den as i128)
        });
        assert_eq!(
            hi.num as i128 * lo.den as i128 - lo.num as i128 * hi.den as i128,
            1
        );
        assert!(lo.den <= 1000 && hi.den <= 1000);
        assert!(lo.to_f64() < 2.0f64.sqrt() && 2.0f64.sqrt() < hi.to_f64());
    }

    #[test]
    fn random_vs_farey_brute() {
        let mut rng = StdRng::seed_from_u64(0x5EED_0808);
        for _ in 0..100 {
            let max_den = rng.gen_range(1i64..=35);
            let target_num = rng.gen_range(0i64..=120);
            let target_den = rng.gen_range(1i64..=40);
            let target = Fraction::new(target_num, target_den);
            let strict = rng.gen_bool(0.5);
            let pred = |f: Fraction<i64>| if strict { f < target } else { f <= target };
            if !pred(Fraction::new(0, 1)) {
                continue;
            }
            let (lo, hi) = frac_binary_search(max_den, pred);
            assert!(pred(lo) && !pred(hi));
            assert!(lo.den <= max_den && hi.den <= max_den);
            assert_eq!(hi.num * lo.den - lo.num * hi.den, 1);

            // Check no fraction with den <= max_den lies strictly between lo and hi.
            for d in 1..=max_den {
                let min_n = (lo.num * d) / lo.den + 1;
                let max_n = (hi.num * d - 1) / hi.den;
                assert!(
                    min_n > max_n,
                    "gap fraction exists for max_den={max_den}: lo={lo} hi={hi}"
                );
            }
        }
    }
}
