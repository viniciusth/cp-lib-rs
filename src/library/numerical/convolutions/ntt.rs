use crate::library::numerical::modular_int::ModInt;

const MOD: u32 = 998_244_353;
const PRIMITIVE_ROOT: u32 = 3;

/// Iterative Number Theoretic Transform for prime modulus `998244353` (primitive root `3`).
/// `a.len()` must be a power of two `<= 2^23` (or empty).
pub fn ntt(a: &mut [ModInt<MOD>], invert: bool) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    assert!(n.is_power_of_two(), "NTT length must be a power of two");
    assert!(n <= (1 << 23), "NTT length exceeds 2^23 for 998244353");

    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let root = ModInt::<MOD>::new(PRIMITIVE_ROOT);
    let mut len = 2;
    while len <= n {
        let half = len >> 1;
        let mut wlen = root.pow((MOD - 1) / len as u32);
        if invert {
            wlen = wlen.inv();
        }
        for i in (0..n).step_by(len) {
            let mut w = ModInt::new(1);
            for j in 0..half {
                let u = a[i + j];
                let v = a[i + j + half] * w;
                a[i + j] = u + v;
                a[i + j + half] = u - v;
                w *= wlen;
            }
        }
        len <<= 1;
    }

    if invert {
        let inv_n = ModInt::new(n as u32).inv();
        for x in a.iter_mut() {
            *x *= inv_n;
        }
    }
}

/// Exact polynomial convolution mod `998244353` in O(n log n) via NTT.
pub fn convolve_ntt(a: &[ModInt<MOD>], b: &[ModInt<MOD>]) -> Vec<ModInt<MOD>> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    if a.len().min(b.len()) <= 32 {
        let mut res = vec![ModInt::new(0); out_len];
        for (i, &ai) in a.iter().enumerate() {
            if ai.0 == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                res[i + j] += ai * bj;
            }
        }
        return res;
    }

    let n = out_len.next_power_of_two();
    let mut fa = Vec::with_capacity(n);
    fa.extend_from_slice(a);
    fa.resize(n, ModInt::new(0));
    let mut fb = Vec::with_capacity(n);
    fb.extend_from_slice(b);
    fb.resize(n, ModInt::new(0));

    ntt(&mut fa, false);
    ntt(&mut fb, false);
    for (x, y) in fa.iter_mut().zip(&fb) {
        *x *= *y;
    }
    ntt(&mut fa, true);
    fa.truncate(out_len);
    fa
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn random_vs_naive() {
        let mut rng = StdRng::seed_from_u64(998244353);
        for _ in 0..80 {
            let na = rng.gen_range(1..=120);
            let nb = rng.gen_range(1..=120);
            let a: Vec<ModInt<MOD>> = (0..na)
                .map(|_| ModInt::new(rng.gen_range(0..MOD)))
                .collect();
            let b: Vec<ModInt<MOD>> = (0..nb)
                .map(|_| ModInt::new(rng.gen_range(0..MOD)))
                .collect();
            let mut expected = vec![ModInt::new(0); na + nb - 1];
            for i in 0..na {
                for j in 0..nb {
                    expected[i + j] += a[i] * b[j];
                }
            }
            assert_eq!(convolve_ntt(&a, &b), expected);
        }
    }

    #[test]
    fn ntt_roundtrip() {
        let mut rng = StdRng::seed_from_u64(12345);
        for k in 0..=8 {
            let n = 1usize << k;
            let orig: Vec<ModInt<MOD>> =
                (0..n).map(|_| ModInt::new(rng.gen_range(0..MOD))).collect();
            let mut v = orig.clone();
            ntt(&mut v, false);
            ntt(&mut v, true);
            assert_eq!(v, orig);
        }
    }
}
