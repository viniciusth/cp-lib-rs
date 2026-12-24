use crate::library::numerical::functions::ext_gcd;

/// Solves `x ≡ r1 (mod m1)` and `x ≡ r2 (mod m2)`, returning `Some((r, lcm))` with `0 <= r < lcm`.
///
/// Handles non-coprime moduli and negative remainders via `ext_gcd` with `i128` intermediates.
/// Requires `m1 > 0`, `m2 > 0`, and `lcm(m1, m2) <= i64::MAX`. Returns `None` if inconsistent.
pub fn crt(r1: i64, m1: i64, r2: i64, m2: i64) -> Option<(i64, i64)> {
    assert!(m1 > 0 && m2 > 0, "moduli must be positive");
    let r1 = r1.rem_euclid(m1);
    let r2 = r2.rem_euclid(m2);
    let (g, p, _) = ext_gcd(m1, m2);
    let diff = r2 as i128 - r1 as i128;
    if diff % g as i128 != 0 {
        return None;
    }
    let m2_g = (m2 / g) as i128;
    let lcm = (m1 / g) as i128 * m2 as i128;
    assert!(lcm <= i64::MAX as i128, "lcm overflows i64");
    let k = ((diff / g as i128).rem_euclid(m2_g) * (p as i128).rem_euclid(m2_g)) % m2_g;
    let r = r1 as i128 + m1 as i128 * k;
    Some((r as i64, lcm as i64))
}

/// Solves a system of congruences `x ≡ r_i (mod m_i)`, returning `Some((r, lcm))` with `0 <= r < lcm`.
///
/// Returns `Some((0, 1))` for an empty slice. Requires each `m_i > 0` and combined `lcm <= i64::MAX`.
pub fn crt_all(congruences: &[(i64, i64)]) -> Option<(i64, i64)> {
    let mut acc = (0i64, 1i64);
    for &(r, m) in congruences {
        acc = crt(acc.0, acc.1, r, m)?;
    }
    Some(acc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn exhaustive_small() {
        for m1 in 1i64..=18 {
            for m2 in 1i64..=18 {
                for r1 in -3..=m1 + 2 {
                    for r2 in -3..=m2 + 2 {
                        let got = crt(r1, m1, r2, m2);
                        let lcm = m1 / ext_gcd(m1, m2).0 * m2;
                        let brute = (0..lcm).find(|&x| {
                            x.rem_euclid(m1) == r1.rem_euclid(m1)
                                && x.rem_euclid(m2) == r2.rem_euclid(m2)
                        });
                        assert_eq!(
                            got,
                            brute.map(|r| (r, lcm)),
                            "r1={r1} m1={m1} r2={r2} m2={m2}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn random_crt_all_vs_brute() {
        assert_eq!(crt_all(&[]), Some((0, 1)));
        let mut rng = StdRng::seed_from_u64(0x5EED_0202);
        for _ in 0..500 {
            let len = rng.gen_range(1..=5);
            let mut congs = Vec::with_capacity(len);
            let mut lcm = 1i64;
            for _ in 0..len {
                let m = rng.gen_range(1i64..=12);
                let g = ext_gcd(lcm, m).0;
                if (lcm / g).saturating_mul(m) > 5000 {
                    break;
                }
                lcm = (lcm / g) * m;
                let r = rng.gen_range(-20i64..=20);
                congs.push((r, m));
            }
            let got = crt_all(&congs);
            let brute = (0..lcm).find(|&x| {
                congs
                    .iter()
                    .all(|&(r, m)| x.rem_euclid(m) == r.rem_euclid(m))
            });
            assert_eq!(got, brute.map(|r| (r, lcm)), "congs={congs:?}");
        }
        // Large coprime moduli near 10^9
        let (r, l) = crt(123_456_789, 1_000_000_007, 987_654_321, 998_244_353).unwrap();
        assert_eq!(r % 1_000_000_007, 123_456_789);
        assert_eq!(r % 998_244_353, 987_654_321);
        assert_eq!(l, 1_000_000_007 * 998_244_353);
    }
}
