use crate::library::numerical::{mod_log::mod_log, pollard_rho::factorize_fast};

fn pow_mod(mut x: u64, mut e: u64, m: u64) -> u64 {
    x %= m;
    let mut res = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            res = (res as u128 * x as u128 % m as u128) as u64;
        }
        x = (x as u128 * x as u128 % m as u128) as u64;
        e >>= 1;
    }
    res
}

/// Smallest primitive root (generator of `(Z/pZ)*`) modulo prime `p >= 2`.
///
/// Uses `factorize_fast(p - 1)` to test prime-power exponents. Returns `1` for `p == 2`.
pub fn primitive_root(p: u64) -> u64 {
    assert!(p >= 2, "p must be a prime >= 2");
    if p == 2 {
        return 1;
    }
    let phi = p - 1;
    let factors = factorize_fast(phi);
    for g in 2..p {
        if factors.iter().all(|&(q, _)| pow_mod(g, phi / q, p) != 1) {
            return g;
        }
    }
    unreachable!("prime p always has a primitive root")
}

/// Solves `x^k ≡ a (mod p)` for prime `p >= 2`, returning `Some(x)` with `0 <= x < p` in O(sqrt(p)).
///
/// Assumes `0^0 == 1` and `p <= i64::MAX` (uses `mod_log`). Returns `None` if no solution exists.
pub fn discrete_root(k: u64, a: u64, p: u64) -> Option<u64> {
    assert!(
        p >= 2 && p <= i64::MAX as u64,
        "p must be prime in [2, i64::MAX]"
    );
    let a = a % p;
    if k == 0 {
        return (a == 1).then_some(1);
    }
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(1);
    }
    let g = primitive_root(p);
    let gk = pow_mod(g, k, p);
    let y = mod_log(gk as i64, a as i64, p as i64)?;
    Some(pow_mod(g, y as u64, p))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::functions::is_prime;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn primitive_root_exhaustive_small() {
        assert_eq!(primitive_root(2), 1);
        for p in 3u64..=200 {
            if !is_prime(p as i64) {
                continue;
            }
            let g = primitive_root(p);
            let mut seen = vec![false; p as usize];
            let mut cur = 1u64;
            for _ in 0..p - 1 {
                seen[cur as usize] = true;
                cur = cur * g % p;
            }
            assert!(seen[1..].iter().all(|&v| v), "p={p} g={g}");
            // Verify g is the smallest
            for cand in 2..g {
                let mut cur = 1u64;
                let mut ord = 0u64;
                loop {
                    cur = cur * cand % p;
                    ord += 1;
                    if cur == 1 {
                        break;
                    }
                }
                assert!(ord < p - 1, "smaller generator {cand} exists for p={p}");
            }
        }
    }

    #[test]
    fn discrete_root_vs_brute() {
        for p in 2u64..=43 {
            if !is_prime(p as i64) {
                continue;
            }
            for k in 0u64..=p + 2 {
                for a in 0u64..p {
                    let brute = (0..p).find(|&x| {
                        if k == 0 {
                            1 % p == a
                        } else {
                            pow_mod(x, k, p) == a
                        }
                    });
                    let got = discrete_root(k, a, p);
                    assert_eq!(got.is_some(), brute.is_some(), "k={k} a={a} p={p}");
                    if let Some(x) = got {
                        assert!(x < p);
                        let lhs = if k == 0 { 1 % p } else { pow_mod(x, k, p) };
                        assert_eq!(lhs, a, "k={k} a={a} p={p} x={x}");
                    }
                }
            }
        }

        let mut rng = StdRng::seed_from_u64(0x5EED_0505);
        for &p in &[998_244_353u64, 1_000_000_007] {
            for _ in 0..40 {
                let x = rng.gen_range(0u64..p);
                let k = rng.gen_range(1u64..=1_000_000_000);
                let a = pow_mod(x, k, p);
                let sol = discrete_root(k, a, p).unwrap();
                assert_eq!(pow_mod(sol, k, p), a);
            }
        }
    }
}
