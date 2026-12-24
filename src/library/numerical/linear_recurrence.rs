use crate::library::math::{field::Field, ring::Ring};

/// Berlekamp-Massey over any `Field`: returns the shortest linear recurrence `[c_1, ..., c_k]`
/// such that `s[i] = sum_{j=1..k} c_j * s[i - j]` for all `i >= k`, in O(n * k).
pub fn berlekamp_massey<T: Field>(s: &[T]) -> Vec<T> {
    let mut c = vec![T::one()];
    let mut b = vec![T::one()];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_delta = T::one();

    for n in 0..s.len() {
        let mut d = s[n].clone();
        for j in 1..=l {
            d = d + c[j].clone() * s[n - j].clone();
        }
        if d == T::zero() {
            m += 1;
        } else {
            let t = c.clone();
            let coef = d.clone() / b_delta.clone();
            if c.len() < b.len() + m {
                c.resize(b.len() + m, T::zero());
            }
            for (j, bj) in b.iter().enumerate() {
                c[j + m] = c[j + m].clone() - coef.clone() * bj.clone();
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_delta = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }

    c[1..=l].iter().map(|x| -x.clone()).collect()
}

/// Kitamasa O(k^2 log n) algorithm for the 0-indexed `n`-th term of a linear recurrence
/// `a[i] = sum_{j=1..k} rec[j - 1] * a[i - j]` given `init[0..k]`.
pub fn nth_term<T: Ring>(rec: &[T], init: &[T], n: u64) -> T {
    if (n as usize) < init.len() && (n as u64) == (n as usize as u64) {
        return init[n as usize].clone();
    }
    let k = rec.len();
    if k == 0 {
        return T::zero();
    }
    assert!(init.len() >= k, "need at least k initial terms");

    let combine = |a: &[T], b: &[T]| -> Vec<T> {
        let mut t = vec![T::zero(); 2 * k - 1];
        for (i, ai) in a.iter().enumerate() {
            if *ai == T::zero() {
                continue;
            }
            for (j, bj) in b.iter().enumerate() {
                t[i + j] = t[i + j].clone() + ai.clone() * bj.clone();
            }
        }
        for i in (k..t.len()).rev() {
            if t[i] == T::zero() {
                continue;
            }
            let ti = t[i].clone();
            for j in 1..=k {
                t[i - j] = t[i - j].clone() + ti.clone() * rec[j - 1].clone();
            }
        }
        t.truncate(k);
        t
    };

    let mut res = vec![T::zero(); k];
    res[0] = T::one();
    let mut base = vec![T::zero(); k];
    if k == 1 {
        base[0] = rec[0].clone();
    } else {
        base[1] = T::one();
    }

    let mut e = n;
    while e > 0 {
        if e & 1 == 1 {
            res = combine(&res, &base);
        }
        e >>= 1;
        if e > 0 {
            base = combine(&base, &base);
        }
    }

    let mut ans = T::zero();
    for i in 0..k {
        ans = ans + res[i].clone() * init[i].clone();
    }
    ans
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::math::fraction::Fraction;
    use crate::library::numerical::modular_int::ModInt;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    const MOD: u32 = 998_244_353;
    type Mint = ModInt<MOD>;

    #[test]
    fn known_recurrences() {
        let fib: Vec<Mint> = vec![0, 1, 1, 2, 3, 5, 8, 13]
            .into_iter()
            .map(Mint::new)
            .collect();
        let rec = berlekamp_massey(&fib);
        assert_eq!(rec, vec![Mint::new(1), Mint::new(1)]);
        assert_eq!(nth_term(&rec, &fib[..2], 10), Mint::new(55));
        assert_eq!(nth_term(&rec, &fib[..2], 0), Mint::new(0));
        assert_eq!(nth_term(&rec, &fib[..2], 1), Mint::new(1));

        // Leading zeros: needs 2*k = 6 terms to uniquely identify order-3 recurrence
        let seq = vec![
            Mint::new(0),
            Mint::new(0),
            Mint::new(5),
            Mint::new(15),
            Mint::new(45),
            Mint::new(135),
        ];
        let r2 = berlekamp_massey(&seq);
        assert_eq!(nth_term(&r2, &seq[..r2.len()], 6), Mint::new(405));

        // Constant zero sequence
        let zeros = vec![Mint::zero(); 5];
        let rz = berlekamp_massey(&zeros);
        assert!(rz.is_empty());
        assert_eq!(nth_term(&rz, &[], 100), Mint::zero());
    }

    #[test]
    fn random_recurrence_recovery_and_kitamasa() {
        let mut rng = StdRng::seed_from_u64(654321);
        for _ in 0..60 {
            let k = rng.gen_range(1..=10);
            let true_rec: Vec<Mint> = (0..k).map(|_| Mint::new(rng.gen_range(0..MOD))).collect();
            let mut s: Vec<Mint> = (0..k).map(|_| Mint::new(rng.gen_range(0..MOD))).collect();
            let total = 2 * k + 8;
            for i in k..total {
                let mut nxt = Mint::zero();
                for j in 1..=k {
                    nxt += true_rec[j - 1] * s[i - j];
                }
                s.push(nxt);
            }

            let recovered = berlekamp_massey(&s);
            assert!(recovered.len() <= k);
            for i in recovered.len()..total {
                let mut val = Mint::zero();
                for j in 1..=recovered.len() {
                    val += recovered[j - 1] * s[i - j];
                }
                assert_eq!(val, s[i]);
            }

            // Compare Kitamasa against direct step-by-step extension up to n = 60
            let mut ext = s.clone();
            for i in total..=60 {
                let mut nxt = Mint::zero();
                for j in 1..=k {
                    nxt += true_rec[j - 1] * ext[i - j];
                }
                ext.push(nxt);
            }
            for n in [0u64, 1, k as u64, (2 * k + 5) as u64, 60] {
                assert_eq!(
                    nth_term(&recovered, &s[..recovered.len()], n),
                    ext[n as usize]
                );
                assert_eq!(nth_term(&true_rec, &s[..k], n), ext[n as usize]);
            }
        }

        // Fraction test
        let frac_seq = vec![
            Fraction::new(1i64, 1),
            Fraction::new(1, 2),
            Fraction::new(1, 4),
            Fraction::new(1, 8),
        ];
        let rf = berlekamp_massey(&frac_seq);
        assert_eq!(rf, vec![Fraction::new(1, 2)]);
        assert_eq!(nth_term(&rf, &frac_seq[..1], 6), Fraction::new(1, 64));
    }
}
