use std::ops::{Div, Mul, Rem};

#[inline]
pub fn gcd<T: Default + Rem<Output = T> + Eq + Copy>(a: T, b: T) -> T {
    if b == T::default() {
        a
    } else {
        gcd(b, a % b)
    }
}

#[inline]
pub fn lcm<T: Default + Rem<Output = T> + Div<Output = T> + Mul<Output = T> + Eq + Copy>(
    a: T,
    b: T,
) -> T {
    a / gcd(a, b) * b
}

/// Returns a vector of pairs (p, cnt) where p is a prime factor
/// and cnt is the number of times it appears
pub fn factorize(mut n: i64) -> Vec<(i64, i64)> {
    let mut res = Vec::new();
    let mut i = 2;
    while i * i <= n {
        let mut cnt = 0;
        while n % i == 0 {
            n = n / i;
            cnt += 1;
        }
        if cnt > 0 {
            res.push((i, cnt));
        }
        i += 1;
    }
    if n > 1 {
        res.push((n, 1));
    }
    res
}

/// Returns all positive divisors of `n` (n >= 1) in increasing order. O(sqrt(n)).
pub fn factorize_divisors(n: i64) -> Vec<i64> {
    let mut small = Vec::new();
    let mut large = Vec::new();
    let mut i = 1;
    while i * i <= n {
        if n % i == 0 {
            small.push(i);
            if i != n / i {
                large.push(n / i);
            }
        }
        i += 1;
    }
    small.extend(large.into_iter().rev());
    small
}

/// Deterministic Miller–Rabin, O(log n) per base.
/// The first 12 primes as bases are proven correct for all n < 3.3e24 (so every i64/u64).
pub fn is_prime(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    let n = n as u64;
    for &p in &BASES {
        if n % p == 0 {
            return n == p;
        }
    }

    let mul = |a: u64, b: u64| (a as u128 * b as u128 % n as u128) as u64;
    let pow = |mut x: u64, mut e: u64| {
        let mut r = 1;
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

/// Modular exponentiation `x^n mod m` in `[0, m)`. Requires `n >= 0`, `m > 0`, and `(m - 1)^2 <= i64::MAX`.
#[inline]
pub fn modpow(mut x: i64, mut n: i64, m: i64) -> i64 {
    assert!(n >= 0, "n must be non-negative");
    assert!(m > 0, "m must be positive");
    assert!(
        (m - 1).checked_mul(m - 1).is_some(),
        "(m-1)^2 must fit in i64"
    );
    x = x.rem_euclid(m);
    let mut res = 1 % m;
    while n > 0 {
        if n & 1 == 1 {
            res = res * x % m;
        }
        x = x * x % m;
        n >>= 1;
    }
    res
}

/// Extended Euclid: returns `(g, x, y)` with `a*x + b*y == g == gcd(a, b)` and `g >= 0`.
/// Works for any signs (including zeros). O(log min(|a|, |b|)).
pub fn ext_gcd(a: i64, b: i64) -> (i64, i64, i64) {
    let (mut r0, mut r1) = (a, b);
    let (mut x0, mut x1) = (1, 0);
    let (mut y0, mut y1) = (0, 1);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (x0, x1) = (x1, x0 - q * x1);
        (y0, y1) = (y1, y0 - q * y1);
    }
    if r0 < 0 {
        (-r0, -x0, -y0)
    } else {
        (r0, x0, y0)
    }
}

/// Inverse of `a` modulo any `m >= 1` (not necessarily prime), in `[0, m)`.
/// Returns `None` if `gcd(a, m) != 1`.
pub fn mod_inv(a: i64, m: i64) -> Option<i64> {
    let (g, x, _) = ext_gcd(a.rem_euclid(m), m);
    (g == 1).then(|| x.rem_euclid(m))
}

/// Euler's totient `phi(n)` in O(sqrt(n)). Requires `n >= 1`.
pub fn phi(mut n: i64) -> i64 {
    assert!(n >= 1, "n must be positive");
    let mut res = n;
    let mut i = 2i64;
    while i <= n / i {
        if n % i == 0 {
            while n % i == 0 {
                n /= i;
            }
            res -= res / i;
        }
        i += 1;
    }
    if n > 1 {
        res -= res / n;
    }
    res
}

/// Euler's totient table `phi[0..=n]` (`phi[0] = 0`, `phi[1] = 1`) in O(n log log n).
pub fn phi_sieve(n: usize) -> Vec<i64> {
    let mut phi: Vec<i64> = (0..=n as i64).collect();
    for i in 2..=n {
        if phi[i] == i as i64 {
            for j in (i..=n).step_by(i) {
                phi[j] -= phi[j] / i as i64;
            }
        }
    }
    phi
}

/// Mobius function table `mu[0..=n]` (`mu[0] = 0`, `mu[1] = 1`) in O(n) via linear sieve.
pub fn mobius_sieve(n: usize) -> Vec<i8> {
    let mut mu = vec![0i8; n + 1];
    let mut is_comp = vec![false; n + 1];
    let mut primes = Vec::new();
    if n >= 1 {
        mu[1] = 1;
    }
    for i in 2..=n {
        if !is_comp[i] {
            primes.push(i);
            mu[i] = -1;
        }
        for &p in &primes {
            if i * p > n {
                break;
            }
            is_comp[i * p] = true;
            if i % p == 0 {
                mu[i * p] = 0;
                break;
            } else {
                mu[i * p] = -mu[i];
            }
        }
    }
    mu
}

/// All primes in the closed interval `[l, r]` in O((r - l + 1) log log r + sqrt(r) log log sqrt(r)).
///
/// Requires `r - l` to fit comfortably in memory (`usize`). Returns empty if `l > r` or `r < 2`.
pub fn segmented_sieve(l: u64, r: u64) -> Vec<u64> {
    if l > r || r < 2 {
        return Vec::new();
    }
    let l = l.max(2);
    let len = (r - l + 1) as usize;
    let limit = {
        let mut s = (r as f64).sqrt() as u64;
        while (s + 1).saturating_mul(s + 1) <= r {
            s += 1;
        }
        while s.saturating_mul(s) > r {
            s -= 1;
        }
        s as usize
    };
    let mut small = vec![true; limit + 1];
    let mut i = 2usize;
    while i * i <= limit {
        if small[i] {
            let mut j = i * i;
            while j <= limit {
                small[j] = false;
                j += i;
            }
        }
        i += 1;
    }

    let mut seg = vec![true; len];
    for p in 2..=limit {
        if !small[p] {
            continue;
        }
        let p64 = p as u64;
        let mut start = match l % p64 {
            0 => l,
            rem => match l.checked_add(p64 - rem) {
                Some(v) => v,
                None => continue,
            },
        };
        let p2 = p64 * p64;
        if start < p2 {
            start = p2;
        }
        if start > r {
            continue;
        }
        let mut j = (start - l) as usize;
        while j < len {
            seg[j] = false;
            j += p;
        }
    }

    (0..len)
        .filter(|&idx| seg[idx])
        .map(|idx| l + idx as u64)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn ext_gcd_identity() {
        for a in -60i64..=60 {
            for b in -60i64..=60 {
                let (g, x, y) = ext_gcd(a, b);
                assert_eq!(g, gcd(a.abs(), b.abs()));
                assert_eq!(a * x + b * y, g);
            }
        }
        let (a, b) = (999_999_999_989, 1_000_000_007);
        let (g, x, y) = ext_gcd(a, b);
        assert_eq!(a as i128 * x as i128 + b as i128 * y as i128, g as i128);
    }

    #[test]
    fn mod_inv_vs_brute() {
        for m in 1i64..=60 {
            for a in -70i64..=70 {
                let expected = (0..m).find(|&v| (a * v).rem_euclid(m) == 1 % m);
                let expected = expected.filter(|_| gcd(a.rem_euclid(m), m) == 1);
                assert_eq!(mod_inv(a, m), expected, "a={a} m={m}");
            }
        }
    }

    #[test]
    fn divisors_vs_brute() {
        assert_eq!(factorize_divisors(1), vec![1]);
        assert_eq!(factorize_divisors(36), vec![1, 2, 3, 4, 6, 9, 12, 18, 36]);
        assert_eq!(factorize_divisors(97), vec![1, 97]);
        for n in 1..=2000 {
            let expected: Vec<i64> = (1..=n).filter(|d| n % d == 0).collect();
            assert_eq!(factorize_divisors(n), expected);
        }
    }

    #[test]
    fn phi_and_mobius_vs_brute() {
        let phis = phi_sieve(500);
        let mus = mobius_sieve(500);
        assert_eq!(phis[0], 0);
        assert_eq!(mus[0], 0);
        assert_eq!(phi_sieve(0), vec![0]);
        assert_eq!(mobius_sieve(0), vec![0]);
        for n in 1..=500 {
            let brute_phi = (1..=n as i64).filter(|&k| gcd(k, n as i64) == 1).count() as i64;
            assert_eq!(phi(n as i64), brute_phi);
            assert_eq!(phis[n], brute_phi);
            let fac = factorize(n as i64);
            let brute_mu: i8 = if fac.iter().any(|&(_, e)| e > 1) {
                0
            } else if fac.len() % 2 == 0 {
                1
            } else {
                -1
            };
            assert_eq!(mus[n], brute_mu);
            // Mobius inversion identity: sum_{d|n} mu(d) == [n == 1]
            let mu_sum: i64 = factorize_divisors(n as i64)
                .into_iter()
                .map(|d| mus[d as usize] as i64)
                .sum();
            assert_eq!(mu_sum, i64::from(n == 1));
        }

        let mut rng = StdRng::seed_from_u64(0x5EED_0606);
        for _ in 0..50 {
            let n = rng.gen_range(1i64..=100_000);
            let fac = factorize(n);
            let expected = fac
                .iter()
                .fold(1i64, |acc, &(p, e)| acc * (p - 1) * p.pow(e as u32 - 1));
            assert_eq!(phi(n), expected);
        }
    }

    #[test]
    fn segmented_sieve_vs_is_prime() {
        assert_eq!(segmented_sieve(0, 1), Vec::<u64>::new());
        assert_eq!(segmented_sieve(10, 5), Vec::<u64>::new());
        assert_eq!(segmented_sieve(2, 2), vec![2]);
        assert_eq!(
            segmented_sieve(0, 30),
            vec![2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
        );

        let mut rng = StdRng::seed_from_u64(0x5EED_0607);
        for _ in 0..40 {
            let l = rng.gen_range(0u64..=1_000_000_000);
            let w = rng.gen_range(0u64..=500);
            let r = l + w;
            let got = segmented_sieve(l, r);
            let want: Vec<u64> = (l..=r).filter(|&x| is_prime(x as i64)).collect();
            assert_eq!(got, want, "l={l} r={r}");
        }
    }
}
