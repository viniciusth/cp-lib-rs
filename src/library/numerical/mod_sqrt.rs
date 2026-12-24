/// Solves `x^2 ≡ a (mod p)` for prime `p` via Tonelli-Shanks in O(log^2 p).
///
/// Returns `Some(x)` with `0 <= x < p` (`p - x` is the other root when `x != 0` and `p > 2`),
/// or `None` if `a` is a quadratic non-residue. Handles `p == 2` and `a ≡ 0 (mod p)`.
pub fn mod_sqrt(a: i64, p: i64) -> Option<i64> {
    assert!(p >= 2, "p must be a prime >= 2");
    let a = a.rem_euclid(p);
    if a == 0 || p == 2 {
        return Some(a);
    }
    let mul = |x: i64, y: i64| (x as u128 * y as u128 % p as u128) as i64;
    let pow = |mut x: i64, mut e: i64| {
        let mut r = 1i64;
        while e > 0 {
            if e & 1 == 1 {
                r = mul(r, x);
            }
            x = mul(x, x);
            e >>= 1;
        }
        r
    };
    if pow(a, (p - 1) / 2) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow(a, (p + 1) / 4);
        return Some(r.min(p - r));
    }

    let mut s = (p - 1).trailing_zeros();
    let q = (p - 1) >> s;
    let mut z = 2i64;
    while pow(z, (p - 1) / 2) != p - 1 {
        z += 1;
    }
    let mut c = pow(z, q);
    let mut t = pow(a, q);
    let mut r = pow(a, (q + 1) / 2);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul(t, t);
        while tt != 1 {
            tt = mul(tt, tt);
            i += 1;
        }
        let b = pow(c, 1i64 << (s - i - 1));
        s = i;
        c = mul(b, b);
        t = mul(t, c);
        r = mul(r, b);
    }
    Some(r.min(p - r))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::functions::is_prime;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn exhaustive_small_primes() {
        for p in 2i64..=150 {
            if !is_prime(p) {
                continue;
            }
            for a in -5i64..=p + 5 {
                let target = a.rem_euclid(p);
                let has_root = (0..p).any(|x| (x * x) % p == target);
                let got = mod_sqrt(a, p);
                assert_eq!(got.is_some(), has_root, "a={a} p={p}");
                if let Some(x) = got {
                    assert!(0 <= x && x < p);
                    assert_eq!((x * x) % p, target, "a={a} p={p}");
                }
            }
        }
    }

    #[test]
    fn random_large_primes() {
        let mut rng = StdRng::seed_from_u64(0x5EED_0404);
        // Test primes with p % 4 == 1 (e.g. 998244353, 17 mod 16, 41, 97, etc.) and p % 4 == 3.
        for &p in &[
            97i64,
            193,
            257,
            65537,
            998_244_353,
            1_000_000_007,
            1_000_000_009,
        ] {
            for _ in 0..100 {
                let x = rng.gen_range(0i64..p);
                let a = (x as i128 * x as i128 % p as i128) as i64;
                let r = mod_sqrt(a, p).unwrap();
                assert_eq!((r as i128 * r as i128 % p as i128) as i64, a);
            }
            // Test random non-residues as well
            for _ in 0..50 {
                let a = rng.gen_range(0i64..p);
                if let Some(r) = mod_sqrt(a, p) {
                    assert_eq!((r as i128 * r as i128 % p as i128) as i64, a);
                }
            }
        }
    }
}
