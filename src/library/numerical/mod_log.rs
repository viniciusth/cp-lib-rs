use std::collections::HashMap;

use crate::library::numerical::functions::gcd;

/// Smallest `x >= 0` with `a^x ≡ b (mod m)` using Baby-Step Giant-Step in O(sqrt(m)).
///
/// Handles `m == 1`, `b == 1` (with `0^0 == 1`), and non-coprime `(a, m)`. Requires `m > 0`.
pub fn mod_log(a: i64, b: i64, m: i64) -> Option<i64> {
    assert!(m > 0, "m must be positive");
    let mut a = a.rem_euclid(m);
    let mut b = b.rem_euclid(m);
    if m == 1 || b == 1 {
        return Some(0);
    }
    let mut k = 1i64;
    let mut add = 0i64;
    let mut m = m;
    loop {
        let g = gcd(a, m);
        if g == 1 {
            break;
        }
        if b % g != 0 {
            return None;
        }
        b /= g;
        m /= g;
        k = (k as i128 * (a / g) as i128 % m as i128) as i64;
        add += 1;
        if k == b {
            return Some(add);
        }
        a %= m;
    }

    let n = {
        let mut n = (m as f64).sqrt() as i64;
        while (n as i128) * (n as i128) < m as i128 {
            n += 1;
        }
        n.max(1)
    };
    let mul = |x: i64, y: i64| (x as i128 * y as i128 % m as i128) as i64;

    let mut table = HashMap::with_capacity(n as usize + 1);
    let mut cur = b;
    for j in 0..=n {
        table.insert(cur, j);
        cur = mul(cur, a);
    }

    let mut an = 1i64;
    let mut base = a;
    let mut e = n;
    while e > 0 {
        if e & 1 == 1 {
            an = mul(an, base);
        }
        base = mul(base, base);
        e >>= 1;
    }

    let mut cur = k;
    for i in 1..=n {
        cur = mul(cur, an);
        if let Some(&j) = table.get(&cur) {
            return Some(add + i * n - j);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_log(a: i64, b: i64, m: i64) -> Option<i64> {
        let a = a.rem_euclid(m);
        let b = b.rem_euclid(m);
        let mut cur = 1 % m;
        for x in 0..=m + 5 {
            if cur == b {
                return Some(x);
            }
            cur = (cur as i128 * a as i128 % m as i128) as i64;
        }
        None
    }

    #[test]
    fn exhaustive_small_and_edges() {
        assert_eq!(mod_log(0, 1, 1), Some(0));
        assert_eq!(mod_log(0, 0, 1), Some(0));
        assert_eq!(mod_log(0, 1, 7), Some(0));
        assert_eq!(mod_log(0, 0, 7), Some(1));
        assert_eq!(mod_log(0, 3, 7), None);

        for m in 1i64..=30 {
            for a in -5i64..=m + 2 {
                for b in -5i64..=m + 2 {
                    assert_eq!(mod_log(a, b, m), brute_log(a, b, m), "a={a} b={b} m={m}");
                }
            }
        }
    }

    #[test]
    fn random_vs_brute() {
        let mut rng = StdRng::seed_from_u64(0x5EED_0303);
        for _ in 0..400 {
            let m = rng.gen_range(1i64..=200);
            let a = rng.gen_range(-200i64..=200);
            let b = rng.gen_range(-200i64..=200);
            assert_eq!(mod_log(a, b, m), brute_log(a, b, m), "a={a} b={b} m={m}");
        }
        // Larger prime modulus check
        let p = 1_000_000_007i64;
        let a = 5i64;
        let x_true = 123_456_789i64;
        let b = {
            let mut r = 1i64;
            let mut base = a;
            let mut e = x_true;
            while e > 0 {
                if e & 1 == 1 {
                    r = (r as i128 * base as i128 % p as i128) as i64;
                }
                base = (base as i128 * base as i128 % p as i128) as i64;
                e >>= 1;
            }
            r
        };
        let x = mod_log(a, b, p).unwrap();
        assert!(x <= x_true);
        let mut check = 1i64;
        let mut base = a;
        let mut e = x;
        while e > 0 {
            if e & 1 == 1 {
                check = (check as i128 * base as i128 % p as i128) as i64;
            }
            base = (base as i128 * base as i128 % p as i128) as i64;
            e >>= 1;
        }
        assert_eq!(check, b);
    }
}
