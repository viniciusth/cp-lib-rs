/// Discrete ternary search on inclusive `[lo, hi]`, returning `(argopt, f(argopt))`.
/// Assumes `f` is unimodal on `[lo, hi]`.
pub fn ternary_search_int(
    mut lo: i64,
    mut hi: i64,
    mut f: impl FnMut(i64) -> i64,
    maximize: bool,
) -> (i64, i64) {
    assert!(lo <= hi, "empty search range [{lo}, {hi}]");
    while (hi as i128 - lo as i128) >= 3 {
        let third = ((hi as i128 - lo as i128) / 3) as i64;
        let m1 = lo + third;
        let m2 = hi - third;
        let f1 = f(m1);
        let f2 = f(m2);
        if (maximize && f1 < f2) || (!maximize && f1 > f2) {
            lo = m1 + 1;
        } else {
            hi = m2 - 1;
        }
    }
    let mut best_x = lo;
    let mut best_v = f(lo);
    for x in lo + 1..=hi {
        let v = f(x);
        if (maximize && v > best_v) || (!maximize && v < best_v) {
            best_v = v;
            best_x = x;
        }
    }
    (best_x, best_v)
}

/// Continuous ternary search on `[lo, hi]` for `iters` steps, returning `(argopt, f(argopt))`.
/// Assumes `f` is unimodal on `[lo, hi]`.
pub fn ternary_search_f64(
    mut lo: f64,
    mut hi: f64,
    iters: usize,
    mut f: impl FnMut(f64) -> f64,
    maximize: bool,
) -> (f64, f64) {
    assert!(lo <= hi, "invalid search interval [{lo}, {hi}]");
    for _ in 0..iters {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        let f1 = f(m1);
        let f2 = f(m2);
        if (maximize && f1 < f2) || (!maximize && f1 > f2) {
            lo = m1;
        } else {
            hi = m2;
        }
    }
    let x = 0.5 * (lo + hi);
    (x, f(x))
}

/// Golden-section search for the minimum on `[lo, hi]` using 1 function evaluation per iteration.
/// Assumes `f` is unimodal on `[lo, hi]`.
pub fn golden_section_search(
    mut lo: f64,
    mut hi: f64,
    iters: usize,
    mut f: impl FnMut(f64) -> f64,
) -> (f64, f64) {
    assert!(lo <= hi, "invalid search interval [{lo}, {hi}]");
    let inv_phi = (5.0_f64.sqrt() - 1.0) * 0.5;
    let mut x1 = hi - inv_phi * (hi - lo);
    let mut x2 = lo + inv_phi * (hi - lo);
    let mut f1 = f(x1);
    let mut f2 = f(x2);

    for _ in 0..iters {
        if f1 < f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - inv_phi * (hi - lo);
            f1 = f(x1);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + inv_phi * (hi - lo);
            f2 = f(x2);
        }
    }
    let x = 0.5 * (lo + hi);
    (x, f(x))
}

/// Adaptive Simpson numerical integration of `f` on `[a, b]` to target absolute error `eps`.
/// Caps recursion depth at 50 to guard against discontinuities.
pub fn adaptive_simpson(a: f64, b: f64, eps: f64, mut f: impl FnMut(f64) -> f64) -> f64 {
    if a == b {
        return 0.0;
    }
    if a > b {
        return -adaptive_simpson(b, a, eps, f);
    }

    fn simpson(a: f64, b: f64, fa: f64, fm: f64, fb: f64) -> f64 {
        (fa + 4.0 * fm + fb) * (b - a) / 6.0
    }

    fn rec<F: FnMut(f64) -> f64>(
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        whole: f64,
        eps: f64,
        depth: usize,
        f: &mut F,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let lm = 0.5 * (a + m);
        let rm = 0.5 * (m + b);
        let flm = f(lm);
        let frm = f(rm);
        let left = simpson(a, m, fa, flm, fm);
        let right = simpson(m, b, fm, frm, fb);
        let delta = left + right - whole;
        if depth == 0 || delta.abs() <= 15.0 * eps {
            return left + right + delta / 15.0;
        }
        rec(a, m, fa, flm, fm, left, eps * 0.5, depth - 1, f)
            + rec(m, b, fm, frm, fb, right, eps * 0.5, depth - 1, f)
    }

    let m = 0.5 * (a + b);
    let fa = f(a);
    let fm = f(m);
    let fb = f(b);
    let whole = simpson(a, b, fa, fm, fb);
    rec(a, b, fa, fm, fb, whole, eps, 50, &mut f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn random_ternary_int_vs_scan() {
        let mut rng = StdRng::seed_from_u64(112358);
        for _ in 0..100 {
            let lo = rng.gen_range(-200..=50);
            let hi = rng.gen_range(lo..=lo + 200);
            let peak = rng.gen_range(lo..=hi);
            let c0 = rng.gen_range(-1000..=1000);
            let a = rng.gen_range(1..=10);
            for maximize in [true, false] {
                let sign = if maximize { -1 } else { 1 };
                let f = |x: i64| c0 + sign * a * (x - peak) * (x - peak);
                let (gx, gv) = ternary_search_int(lo, hi, f, maximize);
                let expected = (lo..=hi).map(|x| (f(x), x)).collect::<Vec<_>>();
                let best_v = if maximize {
                    expected.iter().map(|&(v, _)| v).max().unwrap()
                } else {
                    expected.iter().map(|&(v, _)| v).min().unwrap()
                };
                assert_eq!(gv, best_v);
                assert_eq!(f(gx), best_v);
            }
        }
    }

    #[test]
    fn continuous_search_and_simpson() {
        let mut rng = StdRng::seed_from_u64(4242);
        for _ in 0..50 {
            let lo = rng.gen_range(-20.0..0.0);
            let hi = rng.gen_range(1.0..20.0);
            let x0 = rng.gen_range(lo..hi);
            let (tx, _) = ternary_search_f64(lo, hi, 100, |x| (x - x0) * (x - x0), false);
            assert!((tx - x0).abs() < 1e-7);

            let (tx_max, _) = ternary_search_f64(lo, hi, 100, |x| -(x - x0) * (x - x0), true);
            assert!((tx_max - x0).abs() < 1e-7);

            let (gx, _) = golden_section_search(lo, hi, 80, |x| (x - x0) * (x - x0));
            assert!((gx - x0).abs() < 1e-7);
        }

        // Integrals: sin(x) on [0, pi] == 2, exp(-x^2) or polynomial, reversed bounds
        let s1 = adaptive_simpson(0.0, std::f64::consts::PI, 1e-11, f64::sin);
        assert!((s1 - 2.0).abs() < 1e-10);
        let s2 = adaptive_simpson(std::f64::consts::PI, 0.0, 1e-11, f64::sin);
        assert!((s2 + 2.0).abs() < 1e-10);
        let s3 = adaptive_simpson(0.0, 2.0, 1e-11, |x| x.exp());
        assert!((s3 - (2.0_f64.exp() - 1.0)).abs() < 1e-10);
    }
}
