use std::ops::Neg;

use crate::library::math::field::Field;
use crate::library::numerical::convolutions::ntt::{convolve_ntt, ntt};
use crate::library::numerical::modular_int::ModInt;

const MOD: u32 = 998_244_353;
type Mint = ModInt<MOD>;

/// Polynomial over `ModInt<998244353>` stored as `[c_0, c_1, ..., c_d]` for `sum c_i x^i`.
/// Uses NTT (`998244353`, primitive root `3`) with max transform size `2^23`.
/// Methods truncate inputs/outputs mod `x^n` where specified and trim trailing zeros.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Poly(pub Vec<ModInt<MOD>>);

impl Poly {
    pub fn new(coeffs: Vec<ModInt<MOD>>) -> Self {
        let mut p = Self(coeffs);
        p.trim();
        p
    }

    pub fn zero() -> Self {
        Self(Vec::new())
    }

    pub fn one() -> Self {
        Self(vec![Mint::new(1)])
    }

    pub fn is_zero(&self) -> bool {
        self.0.iter().all(|c| c.0 == 0)
    }

    pub fn trim(&mut self) {
        while self.0.last().map_or(false, |c| c.0 == 0) {
            self.0.pop();
        }
    }

    fn trimmed(&self) -> Self {
        let mut p = self.clone();
        p.trim();
        p
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.0.len().max(rhs.0.len());
        let mut res = vec![Mint::new(0); n];
        for (i, &c) in self.0.iter().enumerate() {
            res[i] += c;
        }
        for (i, &c) in rhs.0.iter().enumerate() {
            res[i] += c;
        }
        Self::new(res)
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        let n = self.0.len().max(rhs.0.len());
        let mut res = vec![Mint::new(0); n];
        for (i, &c) in self.0.iter().enumerate() {
            res[i] += c;
        }
        for (i, &c) in rhs.0.iter().enumerate() {
            res[i] -= c;
        }
        Self::new(res)
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        Self::new(convolve_ntt(&self.0, &rhs.0))
    }

    pub fn deriv(&self) -> Self {
        if self.0.len() <= 1 {
            return Self::zero();
        }
        let mut res = Vec::with_capacity(self.0.len() - 1);
        for (i, &c) in self.0.iter().enumerate().skip(1) {
            res.push(c * i);
        }
        Self::new(res)
    }

    pub fn integ(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let a = self.trimmed();
        let n = a.0.len();
        let mut invs = vec![Mint::new(0); n + 1];
        invs[1] = Mint::new(1);
        for i in 2..=n {
            invs[i] = Mint::new(0) - Mint::new(MOD / i as u32) * invs[(MOD as usize) % i];
        }
        let mut res = vec![Mint::new(0); n + 1];
        for i in 0..n {
            res[i + 1] = a.0[i] * invs[i + 1];
        }
        Self::new(res)
    }

    /// Multiplicative inverse `self^{-1} mod x^n` in O(n log n); requires `self[0] != 0`.
    pub fn inv(&self, n: usize) -> Self {
        if n == 0 {
            return Self::zero();
        }
        assert!(
            self.0.first().map_or(false, |c| c.0 != 0),
            "polynomial inverse requires non-zero constant term"
        );
        let mut b = vec![self.0[0].inv()];
        let mut k = 1;
        while k < n {
            let m = k << 1;
            let fft_len = m << 1;
            let mut fa = Vec::with_capacity(fft_len);
            fa.extend_from_slice(&self.0[..self.0.len().min(m)]);
            fa.resize(fft_len, Mint::new(0));
            let mut fb = Vec::with_capacity(fft_len);
            fb.extend_from_slice(&b);
            fb.resize(fft_len, Mint::new(0));

            ntt(&mut fa, false);
            ntt(&mut fb, false);
            let two = Mint::new(2);
            for i in 0..fft_len {
                fb[i] = fb[i] * (two - fa[i] * fb[i]);
            }
            ntt(&mut fb, true);
            fb.truncate(m.min(n));
            b = fb;
            k = m;
        }
        Self::new(b)
    }

    /// Polynomial Euclidean division `(quotient, remainder)` in O(n log n).
    pub fn divmod(&self, rhs: &Self) -> (Self, Self) {
        let a = self.trimmed();
        let b = rhs.trimmed();
        assert!(!b.0.is_empty(), "division by zero polynomial");
        if a.0.len() < b.0.len() {
            return (Self::zero(), a);
        }
        let n = a.0.len();
        let m = b.0.len();
        let k = n - m + 1;

        if k <= 32 || m <= 32 {
            let mut r = a.0;
            let mut q = vec![Mint::new(0); k];
            let inv_lead = b.0[m - 1].inv();
            for i in (0..k).rev() {
                let coeff = r[i + m - 1] * inv_lead;
                if coeff.0 == 0 {
                    continue;
                }
                q[i] = coeff;
                for j in 0..m {
                    r[i + j] -= coeff * b.0[j];
                }
            }
            r.truncate(m - 1);
            return (Self::new(q), Self::new(r));
        }

        let ar = Self(a.0.iter().rev().take(k).copied().collect());
        let br = Self(b.0.iter().rev().take(k).copied().collect());
        let mut qr = ar.mul(&br.inv(k));
        qr.0.resize(k, Mint::new(0));
        qr.0.reverse();
        let q = Self::new(qr.0);
        let mut r = a.sub(&q.mul(&b));
        r.0.truncate(m - 1);
        r.trim();
        (q, r)
    }

    /// Formal logarithm `ln(self) mod x^n` in O(n log n); requires `self[0] == 1`.
    pub fn ln(&self, n: usize) -> Self {
        if n == 0 {
            return Self::zero();
        }
        assert!(
            self.0.first().map_or(false, |c| c.0 == 1),
            "ln requires constant term == 1"
        );
        let mut d = self.deriv();
        d.0.truncate(n - 1);
        let inv = self.inv(n);
        let mut prod = d.mul(&inv);
        prod.0.truncate(n - 1);
        let mut res = prod.integ();
        res.0.truncate(n);
        res.trim();
        res
    }

    /// Formal exponential `exp(self) mod x^n` in O(n log^2 n); requires `self[0] == 0`.
    pub fn exp(&self, n: usize) -> Self {
        if n == 0 {
            return Self::zero();
        }
        assert!(
            self.0.first().map_or(true, |c| c.0 == 0),
            "exp requires constant term == 0"
        );
        let mut b = Self::one();
        let mut k = 1;
        while k < n {
            k <<= 1;
            let m = k.min(n);
            let ln_b = b.ln(m);
            let f_trunc = Self(self.0[..self.0.len().min(m)].to_vec());
            let mut diff = f_trunc.sub(&ln_b);
            if diff.0.is_empty() {
                diff.0.push(Mint::new(1));
            } else {
                diff.0[0] += Mint::new(1);
            }
            b = b.mul(&diff);
            b.0.truncate(m);
            b.trim();
        }
        b
    }

    /// Formal power `self^e mod x^n` in O(n log^2 n).
    pub fn pow(&self, e: u64, n: usize) -> Self {
        if n == 0 {
            return Self::zero();
        }
        if e == 0 {
            return Self::one();
        }
        let Some(shift) = self.0.iter().position(|c| c.0 != 0) else {
            return Self::zero();
        };
        if (shift as u128) * (e as u128) >= n as u128 {
            return Self::zero();
        }
        let out_shift = shift * (e as usize);
        let m = n - out_shift;
        let c0 = self.0[shift];
        let inv_c0 = c0.inv();
        let g = Self(
            self.0[shift..self.0.len().min(shift + m)]
                .iter()
                .map(|&c| c * inv_c0)
                .collect(),
        );
        let e_mod = Mint::from(e);
        let scaled_ln = Self(g.ln(m).0.into_iter().map(|c| c * e_mod).collect());
        let exp_g = scaled_ln.exp(m);
        let c0_pow = c0.pow((e % (MOD as u64 - 1)) as u32);

        let mut res = vec![Mint::new(0); out_shift + exp_g.0.len()];
        for (i, &c) in exp_g.0.iter().enumerate() {
            res[out_shift + i] = c * c0_pow;
        }
        Self::new(res)
    }

    pub fn eval(&self, x: ModInt<MOD>) -> ModInt<MOD> {
        let mut acc = Mint::new(0);
        for &c in self.0.iter().rev() {
            acc = acc * x + c;
        }
        acc
    }

    /// Evaluates `self` at all points in `xs` in O((deg + m) log^2 m).
    pub fn multipoint_eval(&self, xs: &[ModInt<MOD>]) -> Vec<ModInt<MOD>> {
        let m = xs.len();
        if m == 0 {
            return Vec::new();
        }
        if m <= 16 {
            return xs.iter().map(|&x| self.eval(x)).collect();
        }
        let mut tree = vec![Self::zero(); 4 * m];
        fn build(node: usize, l: usize, r: usize, xs: &[Mint], tree: &mut [Poly]) {
            if r - l == 1 {
                tree[node] = Poly(vec![-xs[l], Mint::new(1)]);
                return;
            }
            let mid = (l + r) >> 1;
            build(node << 1, l, mid, xs, tree);
            build((node << 1) | 1, mid, r, xs, tree);
            tree[node] = tree[node << 1].mul(&tree[(node << 1) | 1]);
        }
        fn solve(
            node: usize,
            l: usize,
            r: usize,
            cur: &Poly,
            xs: &[Mint],
            tree: &[Poly],
            out: &mut [Mint],
        ) {
            if r - l <= 16 {
                for i in l..r {
                    out[i] = cur.eval(xs[i]);
                }
                return;
            }
            let mid = (l + r) >> 1;
            let left_rem = cur.divmod(&tree[node << 1]).1;
            let right_rem = cur.divmod(&tree[(node << 1) | 1]).1;
            solve(node << 1, l, mid, &left_rem, xs, tree, out);
            solve((node << 1) | 1, mid, r, &right_rem, xs, tree, out);
        }
        build(1, 0, m, xs, &mut tree);
        let root_poly = self.divmod(&tree[1]).1;
        let mut out = vec![Mint::new(0); m];
        solve(1, 0, m, &root_poly, xs, &tree, &mut out);
        out
    }
}

impl Neg for &Poly {
    type Output = Poly;
    fn neg(self) -> Poly {
        Poly::new(self.0.iter().map(|&c| -c).collect())
    }
}

impl Neg for Poly {
    type Output = Poly;
    fn neg(self) -> Poly {
        -&self
    }
}

/// Lagrange interpolation in O(n^2): returns coefficients `[c_0, ..., c_{n-1}]` of unique degree `< n`
/// polynomial passing through `pts` (all `x_i` must be distinct).
pub fn lagrange_interpolate<T: Field>(pts: &[(T, T)]) -> Vec<T> {
    let n = pts.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prod = vec![T::zero(); n + 1];
    prod[0] = T::one();
    for (i, (xi, _)) in pts.iter().enumerate() {
        for j in (0..=i).rev() {
            let p = prod[j].clone();
            prod[j + 1] = prod[j + 1].clone() + p.clone();
            prod[j] = -(p * xi.clone());
        }
    }

    let mut ans = vec![T::zero(); n];
    for i in 0..n {
        let (ref xi, ref yi) = pts[i];
        let mut denom = T::one();
        for j in 0..n {
            if i != j {
                denom = denom * (xi.clone() - pts[j].0.clone());
            }
        }
        assert!(
            denom != T::zero(),
            "duplicate x-coordinates in Lagrange interpolation"
        );
        let w = yi.clone() / denom;

        // Synthetic division of `prod` by `(x - xi)`.
        let mut rem = prod[n].clone();
        for k in (0..n).rev() {
            ans[k] = ans[k].clone() + w.clone() * rem.clone();
            rem = prod[k].clone() + xi.clone() * rem;
        }
    }
    ans
}

/// Evaluates the unique degree `< n` polynomial with `f(0..n) = ys` at `x` in O(n).
pub fn lagrange_eval_consecutive<T: Field>(ys: &[T], x: T) -> T {
    let n = ys.len();
    if n == 0 {
        return T::zero();
    }
    if n == 1 {
        return ys[0].clone();
    }

    let mut xs = Vec::with_capacity(n);
    let mut cur = T::zero();
    for i in 0..n {
        if cur == x {
            return ys[i].clone();
        }
        xs.push(cur.clone());
        cur = cur + T::one();
    }

    let mut pref = Vec::with_capacity(n + 1);
    pref.push(T::one());
    for i in 0..n {
        let next = pref[i].clone() * (x.clone() - xs[i].clone());
        pref.push(next);
    }

    let mut suff = vec![T::one(); n + 1];
    for i in (0..n).rev() {
        suff[i] = suff[i + 1].clone() * (x.clone() - xs[i].clone());
    }

    let mut fact = Vec::with_capacity(n);
    fact.push(T::one());
    for i in 1..n {
        fact.push(fact[i - 1].clone() * xs[i].clone());
    }
    let mut inv_fact = vec![T::one(); n];
    inv_fact[n - 1] = T::one() / fact[n - 1].clone();
    for i in (1..n).rev() {
        inv_fact[i - 1] = inv_fact[i].clone() * xs[i].clone();
    }

    let mut ans = T::zero();
    for i in 0..n {
        let term = pref[i].clone()
            * suff[i + 1].clone()
            * ys[i].clone()
            * inv_fact[i].clone()
            * inv_fact[n - 1 - i].clone();
        if (n - 1 - i) & 1 == 1 {
            ans = ans - term;
        } else {
            ans = ans + term;
        }
    }
    ans
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::math::{fraction::Fraction, ring::Ring};
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn rand_poly(rng: &mut StdRng, len: usize, nonzero_const: bool) -> Poly {
        let mut v: Vec<Mint> = (0..len).map(|_| Mint::new(rng.gen_range(0..MOD))).collect();
        if nonzero_const && !v.is_empty() && v[0].0 == 0 {
            v[0] = Mint::new(1);
        }
        Poly::new(v)
    }

    #[test]
    fn inv_divmod_ln_exp_pow() {
        let mut rng = StdRng::seed_from_u64(998244);
        for _ in 0..25 {
            let n = rng.gen_range(1..=45);
            let len = rng.gen_range(1..=45);
            let f = rand_poly(&mut rng, len, true);
            let inv = f.inv(n);
            let mut prod = f.mul(&inv);
            prod.0.truncate(n);
            prod.trim();
            assert_eq!(prod, Poly::one());

            let la = rng.gen_range(0..=50);
            let lb = rng.gen_range(1..=35);
            let a = rand_poly(&mut rng, la, false);
            let b = rand_poly(&mut rng, lb, true);
            let (q, r) = a.divmod(&b);
            assert!(r.0.len() < b.trimmed().0.len());
            assert_eq!(q.mul(&b).add(&r), a.trimmed());

            // exp(ln(1 + x*g)) == 1 + x*g mod x^n
            let lg = rng.gen_range(1..=35);
            let mut g = rand_poly(&mut rng, lg, false);
            if g.0.is_empty() {
                g.0.push(Mint::new(1));
            } else {
                g.0[0] = Mint::new(1);
            }
            let ln_g = g.ln(n);
            let mut exp_ln = ln_g.exp(n);
            let mut g_trunc = Poly::new(g.0[..g.0.len().min(n)].to_vec());
            exp_ln.trim();
            g_trunc.trim();
            assert_eq!(exp_ln, g_trunc);

            // pow vs naive repeated multiplication
            let e = rng.gen_range(0..=8u64);
            let p_fast = f.pow(e, n);
            let mut p_naive = Poly::one();
            for _ in 0..e {
                p_naive = p_naive.mul(&f);
                p_naive.0.truncate(n);
            }
            p_naive.trim();
            assert_eq!(p_fast, p_naive);
        }

        // Shift + huge exponent pow test
        let x2 = Poly(vec![Mint::new(0), Mint::new(0), Mint::new(3), Mint::new(1)]);
        assert_eq!(x2.pow(10, 15), Poly::zero());
        let p = Poly(vec![Mint::new(0), Mint::new(2), Mint::new(5)]);
        assert_eq!(
            p.pow(4, 7),
            Poly(vec![
                Mint::new(0),
                Mint::new(0),
                Mint::new(0),
                Mint::new(0),
                Mint::new(16),
                Mint::new(160),
                Mint::new(600),
            ])
        );
    }

    #[test]
    fn multipoint_eval_and_lagrange() {
        let mut rng = StdRng::seed_from_u64(777);
        for _ in 0..20 {
            let lp = rng.gen_range(0..=70);
            let p = rand_poly(&mut rng, lp, false);
            let m = rng.gen_range(1..=65);
            let xs: Vec<Mint> = (0..m).map(|_| Mint::new(rng.gen_range(0..MOD))).collect();
            let got = p.multipoint_eval(&xs);
            let expected: Vec<Mint> = xs.iter().map(|&x| p.eval(x)).collect();
            assert_eq!(got, expected);
        }

        // Lagrange interpolate & consecutive eval
        let deg = 12;
        let poly = rand_poly(&mut rng, deg, false);
        let mut pts = Vec::new();
        for i in 0..deg {
            let x = Mint::new((i as u32) * 7 + 3);
            pts.push((x, poly.eval(x)));
        }
        let interp = lagrange_interpolate(&pts);
        assert_eq!(Poly::new(interp), poly.trimmed());

        let ys: Vec<Mint> = (0..deg).map(|i| poly.eval(Mint::new(i as u32))).collect();
        for _ in 0..20 {
            let x = Mint::new(rng.gen_range(0..MOD));
            assert_eq!(lagrange_eval_consecutive(&ys, x), poly.eval(x));
        }
        assert_eq!(lagrange_eval_consecutive(&ys, Mint::new(3)), ys[3]);

        // Exact Fraction Lagrange test
        let f_pts = vec![
            (Fraction::new(1i64, 1), Fraction::new(1, 1)),
            (Fraction::new(2, 1), Fraction::new(4, 1)),
            (Fraction::new(3, 1), Fraction::new(9, 1)),
        ];
        assert_eq!(
            lagrange_interpolate(&f_pts),
            vec![Fraction::zero(), Fraction::zero(), Fraction::one()]
        );
    }
}
