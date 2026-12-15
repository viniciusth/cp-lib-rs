/// Computes `sum_{i=0}^{n-1} floor((a * i + b) / m)` in O(log m) time.
///
/// Handles negative `a` and `b` via Euclidean division. Requires `n >= 0`, `m > 0`, and final sum fitting in `i64`.
pub fn floor_sum(n: i64, m: i64, a: i64, b: i64) -> i64 {
    assert!(n >= 0, "n must be non-negative");
    assert!(m > 0, "m must be positive");
    let mut ans: i128 = 0;
    let (mut n, mut m, mut a, mut b) = (n as i128, m as i128, a as i128, b as i128);
    loop {
        if a >= m || a < 0 {
            ans += n * (n - 1) / 2 * a.div_euclid(m);
            a = a.rem_euclid(m);
        }
        if b >= m || b < 0 {
            ans += n * b.div_euclid(m);
            b = b.rem_euclid(m);
        }
        let y_max = a * n + b;
        if y_max < m {
            break;
        }
        n = y_max / m;
        b = y_max % m;
        std::mem::swap(&mut m, &mut a);
    }
    ans as i64
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_floor_sum(n: i64, m: i64, a: i64, b: i64) -> i64 {
        (0..n)
            .map(|i| (a as i128 * i as i128 + b as i128).div_euclid(m as i128) as i64)
            .sum()
    }

    #[test]
    fn exhaustive_small_and_negative() {
        for n in 0i64..=12 {
            for m in 1i64..=10 {
                for a in -12i64..=12 {
                    for b in -12i64..=12 {
                        assert_eq!(
                            floor_sum(n, m, a, b),
                            brute_floor_sum(n, m, a, b),
                            "n={n} m={m} a={a} b={b}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn random_vs_brute() {
        let mut rng = StdRng::seed_from_u64(0x5EED_0707);
        for _ in 0..1000 {
            let n = rng.gen_range(0i64..=300);
            let m = rng.gen_range(1i64..=500);
            let a = rng.gen_range(-2000i64..=2000);
            let b = rng.gen_range(-2000i64..=2000);
            assert_eq!(
                floor_sum(n, m, a, b),
                brute_floor_sum(n, m, a, b),
                "n={n} m={m} a={a} b={b}"
            );
        }
        // Large inputs (ACL sample check: n=10^9, m=1, a=1, b=0 -> n*(n-1)/2)
        assert_eq!(floor_sum(1_000_000_000, 1, 1, 0), 499_999_999_500_000_000);
        assert_eq!(floor_sum(4, 10, 6, 3), 3);
        assert_eq!(floor_sum(6, 5, 4, 3), 13);
    }
}
