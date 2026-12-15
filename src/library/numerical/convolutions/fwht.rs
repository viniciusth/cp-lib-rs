use crate::library::math::{field::Field, ring::Ring};

/// Fast Walsh-Hadamard / Zeta-Mobius transforms over 0-indexed bitmasks `[0, 2^k)`.
/// `a.len()` must be a power of two (or 0); `fwht_xor` requires `2` invertible in `T`.
pub fn fwht_xor<T: Field>(a: &mut [T], invert: bool) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    assert!(n.is_power_of_two(), "FWHT length must be a power of two");

    let mut len = 1;
    while len < n {
        for i in (0..n).step_by(len << 1) {
            for j in 0..len {
                let u = a[i + j].clone();
                let v = a[i + j + len].clone();
                a[i + j] = u.clone() + v.clone();
                a[i + j + len] = u - v;
            }
        }
        len <<= 1;
    }

    if invert {
        let two = T::one() + T::one();
        let inv_n = T::one() / two.pow(n.trailing_zeros() as u64);
        for x in a.iter_mut() {
            *x = x.clone() * inv_n.clone();
        }
    }
}

/// Bitwise-AND zeta/mobius transform (`invert = false` sums supersets).
pub fn fwht_and<T: Ring>(a: &mut [T], invert: bool) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    assert!(n.is_power_of_two(), "FWHT length must be a power of two");

    let mut len = 1;
    while len < n {
        for i in (0..n).step_by(len << 1) {
            for j in 0..len {
                let u = a[i + j].clone();
                let v = a[i + j + len].clone();
                a[i + j] = if invert { u - v } else { u + v };
            }
        }
        len <<= 1;
    }
}

/// Bitwise-OR zeta/mobius transform (`invert = false` sums subsets).
pub fn fwht_or<T: Ring>(a: &mut [T], invert: bool) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    assert!(n.is_power_of_two(), "FWHT length must be a power of two");

    let mut len = 1;
    while len < n {
        for i in (0..n).step_by(len << 1) {
            for j in 0..len {
                let u = a[i + j].clone();
                let v = a[i + j + len].clone();
                a[i + j + len] = if invert { v - u } else { v + u };
            }
        }
        len <<= 1;
    }
}

fn pad_pow2<T: Ring>(a: &[T], n: usize) -> Vec<T> {
    let mut v = Vec::with_capacity(n);
    v.extend_from_slice(a);
    v.resize(n, T::zero());
    v
}

/// Bitwise-XOR convolution `c[i ^ j] += a[i] * b[j]` in O(n log n).
pub fn convolve_xor<T: Field>(a: &[T], b: &[T]) -> Vec<T> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let n = a.len().max(b.len()).next_power_of_two();
    let mut fa = pad_pow2(a, n);
    let mut fb = pad_pow2(b, n);
    fwht_xor(&mut fa, false);
    fwht_xor(&mut fb, false);
    for (x, y) in fa.iter_mut().zip(&fb) {
        *x = x.clone() * y.clone();
    }
    fwht_xor(&mut fa, true);
    fa
}

/// Bitwise-AND convolution `c[i & j] += a[i] * b[j]` in O(n log n).
pub fn convolve_and<T: Ring>(a: &[T], b: &[T]) -> Vec<T> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let n = a.len().max(b.len()).next_power_of_two();
    let mut fa = pad_pow2(a, n);
    let mut fb = pad_pow2(b, n);
    fwht_and(&mut fa, false);
    fwht_and(&mut fb, false);
    for (x, y) in fa.iter_mut().zip(&fb) {
        *x = x.clone() * y.clone();
    }
    fwht_and(&mut fa, true);
    fa
}

/// Bitwise-OR convolution `c[i | j] += a[i] * b[j]` in O(n log n).
pub fn convolve_or<T: Ring>(a: &[T], b: &[T]) -> Vec<T> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let n = a.len().max(b.len()).next_power_of_two();
    let mut fa = pad_pow2(a, n);
    let mut fb = pad_pow2(b, n);
    fwht_or(&mut fa, false);
    fwht_or(&mut fb, false);
    for (x, y) in fa.iter_mut().zip(&fb) {
        *x = x.clone() * y.clone();
    }
    fwht_or(&mut fa, true);
    fa
}

/// Subset convolution `c[mask] = sum_{sub <= mask} a[sub] * b[mask ^ sub]` in O(k^2 2^k) where `n = 2^k`.
pub fn subset_convolution<T: Ring>(a: &[T], b: &[T]) -> Vec<T> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let n = a.len().max(b.len()).next_power_of_two();
    let k = n.trailing_zeros() as usize;

    let mut fa = vec![vec![T::zero(); n]; k + 1];
    let mut fb = vec![vec![T::zero(); n]; k + 1];
    for (mask, val) in a.iter().enumerate() {
        fa[mask.count_ones() as usize][mask] = val.clone();
    }
    for (mask, val) in b.iter().enumerate() {
        fb[mask.count_ones() as usize][mask] = val.clone();
    }
    for p in 0..=k {
        fwht_or(&mut fa[p], false);
        fwht_or(&mut fb[p], false);
    }

    let mut res = vec![T::zero(); n];
    for s in 0..=k {
        let mut fc = vec![T::zero(); n];
        for p in 0..=s {
            let q = s - p;
            for mask in 0..n {
                fc[mask] = fc[mask].clone() + fa[p][mask].clone() * fb[q][mask].clone();
            }
        }
        fwht_or(&mut fc, true);
        for mask in 0..n {
            if mask.count_ones() as usize == s {
                res[mask] = fc[mask].clone();
            }
        }
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::numerical::modular_int::ModInt;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    const MOD: u32 = 998_244_353;
    type Mint = ModInt<MOD>;

    #[test]
    fn random_convolutions_vs_naive() {
        let mut rng = StdRng::seed_from_u64(4096);
        for _ in 0..50 {
            let k = rng.gen_range(0..=6);
            let n = 1usize << k;
            let a_i: Vec<i64> = (0..n).map(|_| rng.gen_range(-50..=50)).collect();
            let b_i: Vec<i64> = (0..n).map(|_| rng.gen_range(-50..=50)).collect();
            let a_m: Vec<Mint> = a_i.iter().map(|&x| Mint::from(x)).collect();
            let b_m: Vec<Mint> = b_i.iter().map(|&x| Mint::from(x)).collect();

            let mut exp_xor = vec![Mint::zero(); n];
            let mut exp_and = vec![0i64; n];
            let mut exp_or = vec![0i64; n];
            let mut exp_sub = vec![0i64; n];
            for i in 0..n {
                for j in 0..n {
                    exp_xor[i ^ j] += a_m[i] * b_m[j];
                    exp_and[i & j] += a_i[i] * b_i[j];
                    exp_or[i | j] += a_i[i] * b_i[j];
                    if (i & j) == 0 {
                        exp_sub[i | j] += a_i[i] * b_i[j];
                    }
                }
            }

            assert_eq!(convolve_xor(&a_m, &b_m), exp_xor);
            assert_eq!(convolve_and(&a_i, &b_i), exp_and);
            assert_eq!(convolve_or(&a_i, &b_i), exp_or);
            assert_eq!(subset_convolution(&a_i, &b_i), exp_sub);
        }
    }
}
