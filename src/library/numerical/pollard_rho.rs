use crate::library::numerical::functions::{gcd, is_prime};

/// Prime factorization of `n` as sorted `(prime, exponent)` pairs in O(n^{1/4}) expected time.
///
/// Uses Pollard's rho with Brent cycle detection, `u128` modular multiplication, and deterministic Miller-Rabin (`is_prime`).
/// Returns an empty vector for `n <= 1`; handles the full `u64` range without overflow.
pub fn factorize_fast(mut n: u64) -> Vec<(u64, u32)> {
    if n <= 1 {
        return Vec::new();
    }
    let mut primes = Vec::new();
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        while n % p == 0 {
            primes.push(p);
            n /= p;
        }
    }
    if n > 1 {
        let mut stack = vec![n];
        while let Some(x) = stack.pop() {
            if x == 1 {
                continue;
            }
            if is_prime_u64(x) {
                primes.push(x);
            } else {
                let d = pollard_brent(x);
                stack.push(d);
                stack.push(x / d);
            }
        }
    }
    primes.sort_unstable();
    let mut res: Vec<(u64, u32)> = Vec::new();
    for p in primes {
        if let Some(last) = res.last_mut() {
            if last.0 == p {
                last.1 += 1;
                continue;
            }
        }
        res.push((p, 1));
    }
    res
}

fn is_prime_u64(n: u64) -> bool {
    if n <= i64::MAX as u64 {
        return is_prime(n as i64);
    }
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &BASES {
        if n % p == 0 {
            return false;
        }
    }
    let mul = |a: u64, b: u64| (a as u128 * b as u128 % n as u128) as u64;
    let pow = |mut x: u64, mut e: u64| {
        let mut r = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                r = mul(r, x);
            }
            x = mul(x, x);
            e >>= 1;
        }
        r
    };
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'base: for &a in &BASES {
        let mut x = pow(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul(x, x);
            if x == n - 1 {
                continue 'base;
            }
        }
        return false;
    }
    true
}

fn pollard_brent(n: u64) -> u64 {
    if n % 2 == 0 {
        return 2;
    }
    let mul = |a: u64, b: u64| (a as u128 * b as u128 % n as u128) as u64;
    for seed in 1u64.. {
        let c = seed % (n - 1) + 1;
        let f = |x: u64| ((x as u128 * x as u128 + c as u128) % n as u128) as u64;
        let mut y = (seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) % (n - 1)) + 1;
        let mut r = 1u64;
        let mut q = 1u64;
        let mut g = 1u64;
        let mut x = 0u64;
        let mut ys = 0u64;
        while g == 1 {
            x = y;
            for _ in 0..r {
                y = f(y);
            }
            let mut k = 0u64;
            while k < r && g == 1 {
                ys = y;
                let lim = (r - k).min(128);
                for _ in 0..lim {
                    y = f(y);
                    q = mul(q, x.abs_diff(y));
                }
                g = gcd(q, n);
                k += lim;
            }
            r <<= 1;
        }
        if g == n {
            loop {
                ys = f(ys);
                g = gcd(x.abs_diff(ys), n);
                if g > 1 {
                    break;
                }
            }
        }
        if g != n {
            return g;
        }
    }
    unreachable!()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::functions::factorize;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn edge_and_large_cases() {
        assert_eq!(factorize_fast(0), vec![]);
        assert_eq!(factorize_fast(1), vec![]);
        assert_eq!(factorize_fast(2), vec![(2, 1)]);
        assert_eq!(factorize_fast(360), vec![(2, 3), (3, 2), (5, 1)]);
        // Large semiprime > i64::MAX: (2^32 - 5) * (2^32 - 17)
        let p1 = (1u64 << 32) - 5;
        let p2 = (1u64 << 32) - 17;
        assert!(is_prime_u64(p1) && is_prime_u64(p2));
        let prod = p1 * p2;
        assert!(prod > i64::MAX as u64);
        assert_eq!(factorize_fast(prod), vec![(p2, 1), (p1, 1)]);
        // Largest u64 prime: 2^64 - 59
        let max_prime = u64::MAX - 58;
        assert_eq!(factorize_fast(max_prime), vec![(max_prime, 1)]);
        assert_eq!(
            factorize_fast(u64::MAX),
            vec![
                (3, 1),
                (5, 1),
                (17, 1),
                (257, 1),
                (641, 1),
                (65537, 1),
                (6700417, 1)
            ]
        );
    }

    #[test]
    fn brent_small_odd_composites() {
        for n in (9u64..=2000).step_by(2) {
            if !is_prime_u64(n) {
                let d = pollard_brent(n);
                assert!(1 < d && d < n && n % d == 0, "n={n} d={d}");
            }
        }
    }

    #[test]
    fn random_vs_trial_division() {
        let mut rng = StdRng::seed_from_u64(0x5EED_0101);
        for n in 2u64..=500 {
            let got = factorize_fast(n);
            let want: Vec<(u64, u32)> = factorize(n as i64)
                .into_iter()
                .map(|(p, e)| (p as u64, e as u32))
                .collect();
            assert_eq!(got, want, "n={n}");
        }
        for _ in 0..300 {
            let n: u64 = rng.gen_range(2..=10_000_000_000);
            let got = factorize_fast(n);
            let want: Vec<(u64, u32)> = factorize(n as i64)
                .into_iter()
                .map(|(p, e)| (p as u64, e as u32))
                .collect();
            assert_eq!(got, want, "n={n}");
        }
        // Check 64-bit random numbers reconstruct cleanly with prime factors.
        for _ in 0..50 {
            let n: u64 = rng.gen_range(1..=u64::MAX);
            let fac = factorize_fast(n);
            let mut prod = 1u64;
            for (i, &(p, e)) in fac.iter().enumerate() {
                assert!(is_prime_u64(p), "non-prime factor {p}");
                assert!(e >= 1);
                if i > 0 {
                    assert!(fac[i - 1].0 < p);
                }
                prod *= p.pow(e);
            }
            assert_eq!(prod, n);
        }
    }
}
