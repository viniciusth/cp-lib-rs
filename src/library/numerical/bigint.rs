//! Arbitrary-precision signed integer.
//!
//! - Limbs are base 10^9, little-endian, so decimal parse/print is O(n).
//! - Multiplication: schoolbook below `KARATSUBA_THRESHOLD` limbs, Karatsuba above.
//! - Division: Knuth's Algorithm D (TAOCP Vol. 2, §4.3.1) adapted to base 10^9.
//! - `/` and `%` truncate toward zero, like Rust's primitive integers.
//!
//! Usage: `let x: BigInt = input.token();`, `BigInt::from(5) * &y`, `x.pow(100)`, `println!("{x}")`.

use std::{
    cmp::Ordering,
    fmt::{self, Write as _},
    iter::{Product, Sum},
    ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Sub, SubAssign},
    str::FromStr,
};

use crate::library::math::ring::Ring;

const BASE: u64 = 1_000_000_000;
const KARATSUBA_THRESHOLD: usize = 32;

#[derive(Clone, PartialEq, Eq, Hash, Default)]
pub struct BigInt {
    /// Never true when `mag` is empty (zero is non-negative).
    neg: bool,
    /// Little-endian base-10^9 limbs, no trailing zeros.
    mag: Vec<u32>,
}

// ---------------------------------------------------------------------------
// Magnitude helpers. Unless stated, slices have no trailing zero limbs.
// ---------------------------------------------------------------------------

fn trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn trimmed(s: &[u32]) -> &[u32] {
    let mut n = s.len();
    while n > 0 && s[n - 1] == 0 {
        n -= 1;
    }
    &s[..n]
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    a.len()
        .cmp(&b.len())
        .then_with(|| a.iter().rev().cmp(b.iter().rev()))
}

/// `a += b`. Touches only `b.len()` limbs plus the carry chain.
fn add_assign_mag(a: &mut Vec<u32>, b: &[u32]) {
    if a.len() < b.len() {
        a.resize(b.len(), 0);
    }
    let mut carry = 0;
    for i in 0..a.len() {
        if i >= b.len() && carry == 0 {
            break;
        }
        let s = a[i] as u64 + b.get(i).map_or(0, |&x| x as u64) + carry;
        carry = (s >= BASE) as u64;
        a[i] = (s - carry * BASE) as u32;
    }
    if carry > 0 {
        a.push(1);
    }
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (a, b) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut res = Vec::with_capacity(a.len() + 1);
    res.extend_from_slice(a);
    add_assign_mag(&mut res, b);
    res
}

/// `a = b - a`, requires `b >= a`.
fn rev_sub_assign_mag(a: &mut Vec<u32>, b: &[u32]) {
    a.resize(b.len(), 0);
    let mut borrow = 0;
    for i in 0..b.len() {
        let mut d = b[i] as i64 - a[i] as i64 - borrow;
        borrow = (d < 0) as i64;
        d += borrow * BASE as i64;
        a[i] = d as u32;
    }
    trim(a);
}

/// `a -= b`, requires `a >= b`.
fn sub_assign_mag(a: &mut Vec<u32>, b: &[u32]) {
    let mut borrow = 0;
    for i in 0..a.len() {
        if i >= b.len() && borrow == 0 {
            break;
        }
        let mut d = a[i] as i64 - b.get(i).map_or(0, |&x| x as i64) - borrow;
        borrow = (d < 0) as i64;
        d += borrow * BASE as i64;
        a[i] = d as u32;
    }
    trim(a);
}

/// `r += x * BASE^shift`. May leave trailing zeros in `r`.
fn add_shifted(r: &mut Vec<u32>, x: &[u32], shift: usize) {
    if r.len() < shift + x.len() {
        r.resize(shift + x.len(), 0);
    }
    let mut carry = 0;
    let mut i = 0;
    while i < x.len() || carry > 0 {
        if shift + i == r.len() {
            r.push(0);
        }
        let s = r[shift + i] as u64 + x.get(i).map_or(0, |&v| v as u64) + carry;
        carry = (s >= BASE) as u64;
        r[shift + i] = (s - carry * BASE) as u32;
        i += 1;
    }
}

fn mul_school(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut res = vec![0u32; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        let mut carry = 0u64;
        for (j, &y) in b.iter().enumerate() {
            let cur = res[i + j] as u64 + x as u64 * y as u64 + carry;
            res[i + j] = (cur % BASE) as u32;
            carry = cur / BASE;
        }
        res[i + b.len()] = carry as u32;
    }
    trim(&mut res);
    res
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (a, b) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    if b.is_empty() {
        return vec![];
    }
    if b.len() < KARATSUBA_THRESHOLD {
        return mul_school(a, b);
    }
    let h = a.len() / 2;
    let (a0, a1) = (trimmed(&a[..h]), &a[h..]);
    if b.len() <= h {
        // Unbalanced: split only `a`.
        let mut r = mul_mag(a0, b);
        add_shifted(&mut r, &mul_mag(a1, b), h);
        trim(&mut r);
        return r;
    }
    let (b0, b1) = (trimmed(&b[..h]), &b[h..]);
    let z0 = mul_mag(a0, b0);
    let z2 = mul_mag(a1, b1);
    let mut z1 = mul_mag(&add_mag(a0, a1), &add_mag(b0, b1));
    sub_assign_mag(&mut z1, &z0);
    sub_assign_mag(&mut z1, &z2);
    let mut r = z0;
    add_shifted(&mut r, &z1, h);
    add_shifted(&mut r, &z2, 2 * h);
    trim(&mut r);
    r
}

fn mul_small_mag(a: &[u32], m: u32) -> Vec<u32> {
    if m == 0 {
        return vec![];
    }
    let mut res = Vec::with_capacity(a.len() + 2);
    let mut carry = 0u64;
    for &x in a {
        let cur = x as u64 * m as u64 + carry;
        res.push((cur % BASE) as u32);
        carry = cur / BASE;
    }
    while carry > 0 {
        res.push((carry % BASE) as u32);
        carry /= BASE;
    }
    res
}

fn divmod_small_mag(a: &[u32], d: u32) -> (Vec<u32>, u32) {
    assert!(d != 0, "division by zero");
    let mut q = vec![0u32; a.len()];
    let mut r = 0u64;
    for i in (0..a.len()).rev() {
        let cur = r * BASE + a[i] as u64;
        q[i] = (cur / d as u64) as u32;
        r = cur % d as u64;
    }
    trim(&mut q);
    (q, r as u32)
}

/// Knuth's Algorithm D. Returns `(a / b, a % b)`.
fn divmod_mag(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
    assert!(!b.is_empty(), "division by zero");
    if cmp_mag(a, b) == Ordering::Less {
        return (vec![], a.to_vec());
    }
    if b.len() == 1 {
        let (q, r) = divmod_small_mag(a, b[0]);
        return (q, if r == 0 { vec![] } else { vec![r] });
    }
    // Normalize so the top limb of v is >= BASE / 2.
    let n = b.len();
    let d = (BASE / (b[n - 1] as u64 + 1)) as u32;
    let mut u = mul_small_mag(a, d);
    u.resize(a.len() + 1, 0);
    let v = mul_small_mag(b, d);
    let (vt, vs) = (v[n - 1] as u64, v[n - 2] as u64);
    let m = a.len() - n;
    let mut q = vec![0u32; m + 1];
    for j in (0..=m).rev() {
        let num = u[j + n] as u64 * BASE + u[j + n - 1] as u64;
        let (mut qhat, mut rhat) = (num / vt, num % vt);
        while qhat >= BASE || qhat * vs > rhat * BASE + u[j + n - 2] as u64 {
            qhat -= 1;
            rhat += vt;
            if rhat >= BASE {
                break;
            }
        }
        // u[j..=j+n] -= qhat * v
        let (mut borrow, mut carry) = (0i64, 0u64);
        for i in 0..n {
            let p = qhat * v[i] as u64 + carry;
            carry = p / BASE;
            let mut t = u[i + j] as i64 - (p % BASE) as i64 - borrow;
            borrow = (t < 0) as i64;
            t += borrow * BASE as i64;
            u[i + j] = t as u32;
        }
        let t = u[j + n] as i64 - carry as i64 - borrow;
        if t < 0 {
            // qhat was one too large: add v back.
            qhat -= 1;
            let mut c = 0;
            for i in 0..n {
                let s = u[i + j] as u64 + v[i] as u64 + c;
                c = (s >= BASE) as u64;
                u[i + j] = (s - c * BASE) as u32;
            }
            u[j + n] = (t + c as i64) as u32;
        } else {
            u[j + n] = t as u32;
        }
        q[j] = qhat as u32;
    }
    trim(&mut q);
    let (r, _) = divmod_small_mag(trimmed(&u[..n]), d);
    (q, r)
}

// ---------------------------------------------------------------------------
// BigInt
// ---------------------------------------------------------------------------

impl BigInt {
    fn from_parts(neg: bool, mut mag: Vec<u32>) -> Self {
        trim(&mut mag);
        Self {
            neg: neg && !mag.is_empty(),
            mag,
        }
    }

    fn from_u128(neg: bool, mut x: u128) -> Self {
        let mut mag = Vec::new();
        while x > 0 {
            mag.push((x % BASE as u128) as u32);
            x /= BASE as u128;
        }
        Self::from_parts(neg, mag)
    }

    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }

    pub fn is_negative(&self) -> bool {
        self.neg
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            mag: self.mag.clone(),
        }
    }

    pub fn pow(&self, e: u64) -> Self {
        Ring::pow(self, e)
    }

    pub fn mul_small(&self, m: u32) -> Self {
        Self::from_parts(self.neg, mul_small_mag(&self.mag, m))
    }

    /// Truncating division by a small value; the remainder has the sign of `self`.
    pub fn divmod_small(&self, d: u32) -> (Self, i64) {
        let (q, r) = divmod_small_mag(&self.mag, d);
        (
            Self::from_parts(self.neg, q),
            if self.neg { -(r as i64) } else { r as i64 },
        )
    }

    /// Truncating division; the remainder has the sign of `self`.
    pub fn divmod(&self, other: &Self) -> (Self, Self) {
        let (q, r) = divmod_mag(&self.mag, &other.mag);
        (
            Self::from_parts(self.neg != other.neg, q),
            Self::from_parts(self.neg, r),
        )
    }

    /// Parses `s` (optional `+`/`-` sign, digits `0-9a-zA-Z`) in the given base, 2..=36.
    pub fn from_base(s: &str, base: u32) -> Result<Self, ParseBigIntError> {
        assert!((2..=36).contains(&base), "base must be in 2..=36");
        if base == 10 {
            return s.parse();
        }
        let (neg, digits) = split_sign(s)?;
        let mut mag = Vec::new();
        // Accumulate digits into `chunk` while `base^len` fits in a u32, then fold into `mag`.
        let (mut chunk, mut pw) = (0u32, 1u32);
        let flush = |mag: &mut Vec<u32>, chunk: u32, pw: u32| {
            let lo_hi = [chunk % BASE as u32, chunk / BASE as u32];
            *mag = add_mag(&mul_small_mag(mag, pw), trimmed(&lo_hi));
        };
        for c in digits.chars() {
            let d = c.to_digit(base).ok_or(ParseBigIntError)?;
            if pw as u64 * base as u64 > u32::MAX as u64 {
                flush(&mut mag, chunk, pw);
                (chunk, pw) = (0, 1);
            }
            chunk = chunk * base + d;
            pw *= base;
        }
        flush(&mut mag, chunk, pw);
        Ok(Self::from_parts(neg, mag))
    }

    /// Formats in the given base, 2..=36, with lowercase digits. Inverse of `from_base`.
    pub fn to_base(&self, base: u32) -> String {
        assert!((2..=36).contains(&base), "base must be in 2..=36");
        if base == 10 {
            return self.to_string();
        }
        // Peel off `k` digits at a time by dividing by `base^k` (largest that fits in a u32).
        let (mut k, mut pw) = (0, 1u32);
        while pw as u64 * base as u64 <= u32::MAX as u64 {
            pw *= base;
            k += 1;
        }
        let mut digits = Vec::new(); // least significant first
        let mut mag = self.mag.clone();
        while !mag.is_empty() {
            let (q, mut r) = divmod_small_mag(&mag, pw);
            mag = q;
            for _ in 0..k {
                if mag.is_empty() && r == 0 {
                    break; // no leading zeros on the top chunk
                }
                digits.push(char::from_digit(r % base, base).unwrap());
                r /= base;
            }
        }
        if digits.is_empty() {
            digits.push('0');
        }
        if self.neg {
            digits.push('-');
        }
        digits.iter().rev().collect()
    }

    /// `None` if the value does not fit in an `i128`.
    pub fn to_i128(&self) -> Option<i128> {
        let mut x: i128 = 0;
        for &limb in self.mag.iter().rev() {
            x = x.checked_mul(BASE as i128)?.checked_add(limb as i128)?;
        }
        Some(if self.neg { -x } else { x })
    }
}

macro_rules! impl_from_int {
    (signed: $($s:ty),*; unsigned: $($u:ty),*) => {
        $(impl From<$s> for BigInt {
            fn from(x: $s) -> Self { Self::from_u128(x < 0, (x as i128).unsigned_abs()) }
        })*
        $(impl From<$u> for BigInt {
            fn from(x: $u) -> Self { Self::from_u128(false, x as u128) }
        })*
    };
}

impl_from_int!(signed: i8, i16, i32, i64, i128, isize; unsigned: u8, u16, u32, u64, u128, usize);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseBigIntError;

/// Splits an optional leading sign; errors if no digits remain.
fn split_sign(s: &str) -> Result<(bool, &str), ParseBigIntError> {
    let (neg, digits) = match s.as_bytes().first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    if digits.is_empty() {
        return Err(ParseBigIntError);
    }
    Ok((neg, digits))
}

impl FromStr for BigInt {
    type Err = ParseBigIntError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let (neg, digits) = split_sign(s)?;
        let b = digits.as_bytes();
        if !b.iter().all(u8::is_ascii_digit) {
            return Err(ParseBigIntError);
        }
        let mut mag = Vec::with_capacity(b.len() / 9 + 1);
        let mut end = b.len();
        while end > 0 {
            let start = end.saturating_sub(9);
            mag.push(
                b[start..end]
                    .iter()
                    .fold(0, |acc, &c| acc * 10 + (c - b'0') as u32),
            );
            end = start;
        }
        Ok(Self::from_parts(neg, mag))
    }
}

impl fmt::Display for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut s = String::with_capacity(self.mag.len() * 9);
        match self.mag.split_last() {
            None => s.push('0'),
            Some((top, rest)) => {
                write!(s, "{top}")?;
                for x in rest.iter().rev() {
                    write!(s, "{x:09}")?;
                }
            }
        }
        f.pad_integral(!self.neg, "", &s)
    }
}

impl fmt::Debug for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, f)
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.neg, other.neg) {
            (false, true) => Ordering::Greater,
            (true, false) => Ordering::Less,
            (false, false) => cmp_mag(&self.mag, &other.mag),
            (true, true) => cmp_mag(&other.mag, &self.mag),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ring for BigInt {
    fn zero() -> Self {
        Self::default()
    }

    fn one() -> Self {
        Self {
            neg: false,
            mag: vec![1],
        }
    }
}

impl Neg for BigInt {
    type Output = BigInt;
    fn neg(mut self) -> BigInt {
        self.neg = !self.neg && !self.mag.is_empty();
        self
    }
}

impl Neg for &BigInt {
    type Output = BigInt;
    fn neg(self) -> BigInt {
        -self.clone()
    }
}

impl BigInt {
    /// `self += (-1)^b_neg * b_mag`, reusing `self`'s buffer.
    fn add_signed_assign(&mut self, b_neg: bool, b: &[u32]) {
        if self.neg == b_neg {
            add_assign_mag(&mut self.mag, b);
        } else if cmp_mag(&self.mag, b) != Ordering::Less {
            sub_assign_mag(&mut self.mag, b);
        } else {
            rev_sub_assign_mag(&mut self.mag, b);
            self.neg = b_neg;
        }
        if self.mag.is_empty() {
            self.neg = false;
        }
    }
}

// Add/Sub run in place: owned operands donate their buffer, and only `&a op &b` allocates.

impl AddAssign<&BigInt> for BigInt {
    fn add_assign(&mut self, r: &BigInt) {
        self.add_signed_assign(r.neg, &r.mag);
    }
}

impl SubAssign<&BigInt> for BigInt {
    fn sub_assign(&mut self, r: &BigInt) {
        self.add_signed_assign(!r.neg, &r.mag);
    }
}

impl AddAssign<BigInt> for BigInt {
    fn add_assign(&mut self, r: BigInt) {
        *self += &r;
    }
}

impl SubAssign<BigInt> for BigInt {
    fn sub_assign(&mut self, r: BigInt) {
        *self -= &r;
    }
}

impl Add<&BigInt> for BigInt {
    type Output = BigInt;
    fn add(mut self, r: &BigInt) -> BigInt {
        self += r;
        self
    }
}

impl Add<BigInt> for &BigInt {
    type Output = BigInt;
    fn add(self, r: BigInt) -> BigInt {
        r + self
    }
}

impl Add<BigInt> for BigInt {
    type Output = BigInt;
    fn add(self, r: BigInt) -> BigInt {
        // Reuse the longer buffer so it is less likely to need to grow.
        if self.mag.len() >= r.mag.len() {
            self + &r
        } else {
            r + &self
        }
    }
}

impl Add<&BigInt> for &BigInt {
    type Output = BigInt;
    fn add(self, r: &BigInt) -> BigInt {
        if self.mag.len() >= r.mag.len() {
            self.clone() + r
        } else {
            r.clone() + self
        }
    }
}

impl Sub<&BigInt> for BigInt {
    type Output = BigInt;
    fn sub(mut self, r: &BigInt) -> BigInt {
        self -= r;
        self
    }
}

impl Sub<BigInt> for &BigInt {
    type Output = BigInt;
    fn sub(self, r: BigInt) -> BigInt {
        -(r - self)
    }
}

impl Sub<BigInt> for BigInt {
    type Output = BigInt;
    fn sub(self, r: BigInt) -> BigInt {
        if self.mag.len() >= r.mag.len() {
            self - &r
        } else {
            -(r - &self)
        }
    }
}

impl Sub<&BigInt> for &BigInt {
    type Output = BigInt;
    fn sub(self, r: &BigInt) -> BigInt {
        if self.mag.len() >= r.mag.len() {
            self.clone() - r
        } else {
            -(r.clone() - self)
        }
    }
}

impl Mul<&BigInt> for &BigInt {
    type Output = BigInt;
    fn mul(self, r: &BigInt) -> BigInt {
        BigInt::from_parts(self.neg != r.neg, mul_mag(&self.mag, &r.mag))
    }
}

impl Div<&BigInt> for &BigInt {
    type Output = BigInt;
    fn div(self, r: &BigInt) -> BigInt {
        self.divmod(r).0
    }
}

impl Rem<&BigInt> for &BigInt {
    type Output = BigInt;
    fn rem(self, r: &BigInt) -> BigInt {
        self.divmod(r).1
    }
}

// Mul/Div/Rem need a separate output buffer anyway, so these just forward to `&a op &b`.
macro_rules! forward_binop {
    ($($Op:ident $op:ident $OpAssign:ident $op_assign:ident),*) => {$(
        impl $Op<BigInt> for BigInt {
            type Output = BigInt;
            fn $op(self, r: BigInt) -> BigInt { (&self).$op(&r) }
        }
        impl $Op<&BigInt> for BigInt {
            type Output = BigInt;
            fn $op(self, r: &BigInt) -> BigInt { (&self).$op(r) }
        }
        impl $Op<BigInt> for &BigInt {
            type Output = BigInt;
            fn $op(self, r: BigInt) -> BigInt { self.$op(&r) }
        }
        impl $OpAssign<BigInt> for BigInt {
            fn $op_assign(&mut self, r: BigInt) { *self = (&*self).$op(&r); }
        }
        impl $OpAssign<&BigInt> for BigInt {
            fn $op_assign(&mut self, r: &BigInt) { *self = (&*self).$op(r); }
        }
    )*};
}

forward_binop!(
    Mul mul MulAssign mul_assign,
    Div div DivAssign div_assign,
    Rem rem RemAssign rem_assign
);

impl Sum for BigInt {
    fn sum<I: Iterator<Item = BigInt>>(iter: I) -> Self {
        iter.fold(BigInt::zero(), |a, b| a + b)
    }
}

impl Product for BigInt {
    fn product<I: Iterator<Item = BigInt>>(iter: I) -> Self {
        iter.fold(BigInt::one(), |a, b| a * b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn limbs(&mut self, n: usize) -> Vec<u32> {
            let mut v: Vec<u32> = (0..n).map(|_| (self.next() % BASE) as u32).collect();
            if let Some(top) = v.last_mut() {
                *top = (*top).max(1);
            }
            v
        }
    }

    #[test]
    fn matches_i128() {
        let mut rng = Rng(0x9E3779B97F4A7C15);
        for _ in 0..20000 {
            let x = (rng.next() as i64 >> (rng.next() % 64)) as i128;
            let y = (rng.next() as i64 >> (rng.next() % 64)) as i128;
            let (a, b) = (BigInt::from(x), BigInt::from(y));
            assert_eq!((&a + &b).to_i128(), Some(x + y));
            assert_eq!((&a - &b).to_i128(), Some(x - y));
            assert_eq!((&a * &b).to_i128(), Some(x * y));
            assert_eq!(a.cmp(&b), x.cmp(&y));
            if y != 0 {
                assert_eq!((&a / &b).to_i128(), Some(x / y));
                assert_eq!((&a % &b).to_i128(), Some(x % y));
            }
            assert_eq!(a.to_string(), x.to_string());
            assert_eq!(x.to_string().parse::<BigInt>().unwrap(), a);
        }
    }

    #[test]
    fn karatsuba_matches_schoolbook() {
        let mut rng = Rng(12345);
        for _ in 0..200 {
            let (n, m) = ((rng.next() % 300) as usize, (rng.next() % 300) as usize);
            let (a, b) = (rng.limbs(n), rng.limbs(m));
            assert_eq!(mul_mag(&a, &b), mul_school(&a, &b));
        }
    }

    #[test]
    fn division_identity() {
        let mut rng = Rng(777);
        for _ in 0..2000 {
            let (n, m) = ((rng.next() % 60) as usize, 1 + (rng.next() % 30) as usize);
            let (sa, sb) = (rng.next() & 1 == 1, rng.next() & 1 == 1);
            let a = BigInt::from_parts(sa, rng.limbs(n));
            let b = BigInt::from_parts(sb, rng.limbs(m));
            let (q, r) = a.divmod(&b);
            assert_eq!(&q * &b + &r, a);
            assert!(r.abs() < b.abs());
            assert!(r.is_zero() || r.is_negative() == a.is_negative());
        }
    }

    fn i128_to_base(x: i128, base: u32) -> String {
        let mut u = x.unsigned_abs();
        let mut s = Vec::new();
        loop {
            s.push(std::char::from_digit((u % base as u128) as u32, base).unwrap());
            u /= base as u128;
            if u == 0 {
                break;
            }
        }
        if x < 0 {
            s.push('-');
        }
        s.iter().rev().collect()
    }

    #[test]
    fn from_base_matches_i128() {
        let mut rng = Rng(4242);
        for _ in 0..20000 {
            let x = ((rng.next() as i128) << 63 | rng.next() as i128) >> (rng.next() % 127);
            let base = 2 + (rng.next() % 35) as u32;
            let mut s = i128_to_base(x, base);
            if rng.next() & 1 == 1 {
                s = s.to_uppercase();
            }
            assert_eq!(
                BigInt::from_base(&s, base).unwrap().to_i128(),
                Some(x),
                "{s} base {base}"
            );
        }
    }

    #[test]
    fn from_base_big_and_errors() {
        let two_200 = BigInt::from(2).pow(200);
        assert_eq!(
            BigInt::from_base(&format!("1{}", "0".repeat(200)), 2).unwrap(),
            two_200
        );
        assert_eq!(
            BigInt::from_base(&format!("-1{}", "0".repeat(50)), 16).unwrap(),
            -two_200
        );
        assert_eq!(BigInt::from_base("-0", 7).unwrap(), BigInt::zero());
        assert!(BigInt::from_base("102", 2).is_err());
        assert!(BigInt::from_base("", 16).is_err());
        assert!(BigInt::from_base("+", 16).is_err());
        assert!(BigInt::from_base("1g", 16).is_err());
    }

    #[test]
    fn to_base_matches_i128() {
        let mut rng = Rng(9001);
        for _ in 0..20000 {
            let x = ((rng.next() as i128) << 63 | rng.next() as i128) >> (rng.next() % 127);
            let base = 2 + (rng.next() % 35) as u32;
            assert_eq!(
                BigInt::from(x).to_base(base),
                i128_to_base(x, base),
                "{x} base {base}"
            );
        }
    }

    #[test]
    fn to_base_round_trip_big() {
        let mut rng = Rng(31337);
        for _ in 0..500 {
            let n = (rng.next() % 40) as usize;
            let neg = rng.next() & 1 == 1;
            let x = BigInt::from_parts(neg, rng.limbs(n));
            let base = 2 + (rng.next() % 35) as u32;
            assert_eq!(BigInt::from_base(&x.to_base(base), base).unwrap(), x);
        }
        let two_200 = BigInt::from(2).pow(200);
        assert_eq!(two_200.to_base(2), format!("1{}", "0".repeat(200)));
        assert_eq!((-two_200).to_base(16), format!("-1{}", "0".repeat(50)));
        assert_eq!(BigInt::zero().to_base(3), "0");
    }

    #[test]
    fn add_sub_all_forms_match_i128() {
        let mut rng = Rng(2718);
        for _ in 0..20000 {
            let x = (rng.next() as i64 >> (rng.next() % 64)) as i128;
            let y = (rng.next() as i64 >> (rng.next() % 64)) as i128;
            let (a, b) = (BigInt::from(x), BigInt::from(y));
            let (sum, diff) = (Some(x + y), Some(x - y));
            assert_eq!((a.clone() + b.clone()).to_i128(), sum);
            assert_eq!((a.clone() + &b).to_i128(), sum);
            assert_eq!((&a + b.clone()).to_i128(), sum);
            assert_eq!((&a + &b).to_i128(), sum);
            assert_eq!((a.clone() - b.clone()).to_i128(), diff);
            assert_eq!((a.clone() - &b).to_i128(), diff);
            assert_eq!((&a - b.clone()).to_i128(), diff);
            assert_eq!((&a - &b).to_i128(), diff);
            let mut c = a.clone();
            c += &b;
            assert_eq!(c.to_i128(), sum);
            c -= b.clone();
            c -= &b;
            assert_eq!(c.to_i128(), diff);
            c += b.clone();
            assert_eq!(c, a);
        }
    }

    #[test]
    fn add_sub_in_place_big() {
        let mut rng = Rng(1618);
        for _ in 0..2000 {
            let (n, m) = ((rng.next() % 50) as usize, (rng.next() % 50) as usize);
            let (sa, sb) = (rng.next() & 1 == 1, rng.next() & 1 == 1);
            let a = BigInt::from_parts(sa, rng.limbs(n));
            let b = BigInt::from_parts(sb, rng.limbs(m));
            let mut c = a.clone();
            c += &b;
            assert_eq!(&c - &b, a);
            assert_eq!(c.clone() - a.clone(), b);
            c -= &a;
            assert_eq!(c, b);
            assert_eq!(&a - &b, -(&b - &a));
            assert_eq!(a.clone() - b.clone() + b.clone(), a);
            // All-carry and all-borrow chains.
            let top = BigInt::from(10).pow(9 * n as u64);
            assert_eq!(&(&top - &BigInt::one()) + &BigInt::one(), top);
            assert_eq!(&(&BigInt::one() - &top) + &top, BigInt::one());
        }
    }

    #[test]
    fn pow_and_format() {
        assert_eq!(
            BigInt::from(2).pow(100).to_string(),
            "1267650600228229401496703205376"
        );
        assert_eq!(BigInt::from(-3).pow(3), BigInt::from(-27));
        assert_eq!("-000".parse::<BigInt>().unwrap(), BigInt::zero());
        assert_eq!(BigInt::zero().to_string(), "0");
        assert_eq!(format!("{:>5}", BigInt::from(-12)), "  -12");
        assert!("12a".parse::<BigInt>().is_err() && "-".parse::<BigInt>().is_err());
    }
}
