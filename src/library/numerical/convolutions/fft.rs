/// Iterative Cooley-Tukey FFT on `(re, im)` pairs; `a.len()` must be a power of two (or 0).
/// `convolve_mod` uses 15-bit splitting for exact convolution mod `m` (accurate up to `m ~ 10^9`, `n ~ 2^19`).
pub fn fft(a: &mut [(f64, f64)], invert: bool) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    assert!(n.is_power_of_two(), "FFT length must be a power of two");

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

    let sign = if invert { -1.0 } else { 1.0 };
    let base = 2.0 * std::f64::consts::PI / n as f64 * sign;
    let roots: Vec<(f64, f64)> = (0..n / 2)
        .map(|k| {
            let ang = base * k as f64;
            (ang.cos(), ang.sin())
        })
        .collect();

    let mut len = 2;
    while len <= n {
        let half = len >> 1;
        let step = n / len;
        for i in (0..n).step_by(len) {
            for j in 0..half {
                let w = roots[j * step];
                let u = a[i + j];
                let vr = a[i + j + half];
                let v = (vr.0 * w.0 - vr.1 * w.1, vr.0 * w.1 + vr.1 * w.0);
                a[i + j] = (u.0 + v.0, u.1 + v.1);
                a[i + j + half] = (u.0 - v.0, u.1 - v.1);
            }
        }
        len <<= 1;
    }

    if invert {
        let inv_n = 1.0 / n as f64;
        for x in a.iter_mut() {
            x.0 *= inv_n;
            x.1 *= inv_n;
        }
    }
}

/// Exact integer convolution via 2-in-1 FFT in O(n log n); outputs may overflow `f64` precision above ~2^52.
pub fn convolve_i64(a: &[i64], b: &[i64]) -> Vec<i64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    let n = out_len.next_power_of_two();
    let mut p = vec![(0.0, 0.0); n];
    for (i, &x) in a.iter().enumerate() {
        p[i].0 = x as f64;
    }
    for (i, &x) in b.iter().enumerate() {
        p[i].1 = x as f64;
    }
    fft(&mut p, false);

    let mut q = vec![(0.0, 0.0); n];
    for k in 0..n {
        let nk = (n - k) & (n - 1);
        let u = p[k];
        let v = (p[nk].0, -p[nk].1);
        let ak = ((u.0 + v.0) * 0.5, (u.1 + v.1) * 0.5);
        let bk = ((u.1 - v.1) * 0.5, -(u.0 - v.0) * 0.5);
        q[k] = (ak.0 * bk.0 - ak.1 * bk.1, ak.0 * bk.1 + ak.1 * bk.0);
    }
    fft(&mut q, true);

    q[..out_len]
        .iter()
        .map(|&(re, _)| re.round() as i64)
        .collect()
}

/// Exact convolution modulo `m` via 15-bit splitting and 4-FFT packing in O(n log n).
pub fn convolve_mod(a: &[u64], b: &[u64], m: u64) -> Vec<u64> {
    assert!(m > 0, "modulus must be positive");
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    if m == 1 {
        return vec![0; out_len];
    }
    let n = out_len.next_power_of_two();
    let mask = (1u64 << 15) - 1;

    let mut fa = vec![(0.0, 0.0); n];
    let mut fb = vec![(0.0, 0.0); n];
    for (i, &x) in a.iter().enumerate() {
        let v = x % m;
        fa[i] = ((v & mask) as f64, (v >> 15) as f64);
    }
    for (i, &x) in b.iter().enumerate() {
        let v = x % m;
        fb[i] = ((v & mask) as f64, (v >> 15) as f64);
    }

    fft(&mut fa, false);
    fft(&mut fb, false);

    let mut r1 = vec![(0.0, 0.0); n];
    let mut r2 = vec![(0.0, 0.0); n];
    let cmul = |x: (f64, f64), y: (f64, f64)| (x.0 * y.0 - x.1 * y.1, x.0 * y.1 + x.1 * y.0);
    for k in 0..n {
        let nk = (n - k) & (n - 1);
        let ua = fa[k];
        let va = (fa[nk].0, -fa[nk].1);
        let a0 = ((ua.0 + va.0) * 0.5, (ua.1 + va.1) * 0.5);
        let a1 = ((ua.1 - va.1) * 0.5, -(ua.0 - va.0) * 0.5);

        let ub = fb[k];
        let vb = (fb[nk].0, -fb[nk].1);
        let b0 = ((ub.0 + vb.0) * 0.5, (ub.1 + vb.1) * 0.5);
        let b1 = ((ub.1 - vb.1) * 0.5, -(ub.0 - vb.0) * 0.5);

        let p00 = cmul(a0, b0);
        let p01 = cmul(a0, b1);
        let p10 = cmul(a1, b0);
        let p11 = cmul(a1, b1);
        let mid = (p01.0 + p10.0, p01.1 + p10.1);
        // Pack p00 + i * (p01 + p10) since real(ifft) = a0*b0 and imag(ifft) = a0*b1 + a1*b0.
        r1[k] = (p00.0 - mid.1, p00.1 + mid.0);
        r2[k] = p11;
    }

    fft(&mut r1, true);
    fft(&mut r2, true);

    let m128 = m as u128;
    let mut res = Vec::with_capacity(out_len);
    for i in 0..out_len {
        let c0 = (r1[i].0.round() as i128).rem_euclid(m128 as i128) as u128;
        let c1 = (r1[i].1.round() as i128).rem_euclid(m128 as i128) as u128;
        let c2 = (r2[i].0.round() as i128).rem_euclid(m128 as i128) as u128;
        let val = (c0 + ((c1 << 15) % m128) + ((c2 << 30) % m128)) % m128;
        res.push(val as u64);
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn empty_and_single() {
        assert_eq!(convolve_i64(&[], &[1, 2]), Vec::<i64>::new());
        assert_eq!(convolve_i64(&[3], &[-4]), vec![-12]);
        assert_eq!(convolve_mod(&[5], &[7], 1), vec![0]);
    }

    #[test]
    fn random_convolve_i64_vs_naive() {
        let mut rng = StdRng::seed_from_u64(5150);
        for _ in 0..80 {
            let na = rng.gen_range(1..=60);
            let nb = rng.gen_range(1..=60);
            let a: Vec<i64> = (0..na).map(|_| rng.gen_range(-10_000..=10_000)).collect();
            let b: Vec<i64> = (0..nb).map(|_| rng.gen_range(-10_000..=10_000)).collect();
            let mut expected = vec![0i64; na + nb - 1];
            for i in 0..na {
                for j in 0..nb {
                    expected[i + j] += a[i] * b[j];
                }
            }
            assert_eq!(convolve_i64(&a, &b), expected);
        }
    }

    #[test]
    fn random_convolve_mod_vs_naive() {
        let mut rng = StdRng::seed_from_u64(8080);
        let mods = [2u64, 1_000_000_007, 998_244_353, 1_000_000_009];
        for &m in &mods {
            for _ in 0..40 {
                let na = rng.gen_range(1..=70);
                let nb = rng.gen_range(1..=70);
                let a: Vec<u64> = (0..na).map(|_| rng.gen_range(0..m)).collect();
                let b: Vec<u64> = (0..nb).map(|_| rng.gen_range(0..m)).collect();
                let mut expected = vec![0u128; na + nb - 1];
                for i in 0..na {
                    for j in 0..nb {
                        expected[i + j] =
                            (expected[i + j] + a[i] as u128 * b[j] as u128) % m as u128;
                    }
                }
                let expected: Vec<u64> = expected.into_iter().map(|x| x as u64).collect();
                assert_eq!(convolve_mod(&a, &b, m), expected);
            }
        }
    }
}
