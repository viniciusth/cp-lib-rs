use std::{
    cmp::Ordering,
    fmt,
    ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign},
};

use crate::library::math::ring::Ring;

/// Exact reduced rational `num / den`.
/// Invariant: `den > 0` and `gcd(|num|, den) == 1` (`0` is `0 / 1`).
/// Uses `i128` intermediates on `Fraction<i64>` and `Fraction<i32>` to avoid overflow in arithmetic and comparisons.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Fraction<T> {
    pub num: T,
    pub den: T,
}

/// Signed integer backing type convertible to/from `i128` for `Fraction<T>`.
pub trait FracInt: Copy + Ord + PartialEq + fmt::Debug + fmt::Display {
    fn to_i128(self) -> i128;
    fn from_i128(v: i128) -> Self;
}

impl FracInt for i32 {
    fn to_i128(self) -> i128 {
        self as i128
    }
    fn from_i128(v: i128) -> Self {
        v as i32
    }
}

impl FracInt for i64 {
    fn to_i128(self) -> i128 {
        self as i128
    }
    fn from_i128(v: i128) -> Self {
        v as i64
    }
}

impl FracInt for i128 {
    fn to_i128(self) -> i128 {
        self
    }
    fn from_i128(v: i128) -> Self {
        v
    }
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

impl<T: FracInt> Fraction<T> {
    pub fn new(num: T, den: T) -> Self {
        Self::from_i128_pair(num.to_i128(), den.to_i128())
    }

    fn from_i128_pair(mut num: i128, mut den: i128) -> Self {
        assert!(den != 0, "division by zero");
        if den < 0 {
            num = -num;
            den = -den;
        }
        if num == 0 {
            return Self {
                num: T::from_i128(0),
                den: T::from_i128(1),
            };
        }
        let g = gcd_i128(num, den);
        Self {
            num: T::from_i128(num / g),
            den: T::from_i128(den / g),
        }
    }

    pub fn abs(self) -> Self {
        Self {
            num: T::from_i128(self.num.to_i128().abs()),
            den: self.den,
        }
    }

    pub fn to_f64(self) -> f64 {
        self.num.to_i128() as f64 / self.den.to_i128() as f64
    }
}

impl<T: FracInt> Default for Fraction<T> {
    fn default() -> Self {
        Self::new(T::from_i128(0), T::from_i128(1))
    }
}

impl<T: FracInt> From<T> for Fraction<T> {
    fn from(x: T) -> Self {
        Self::new(x, T::from_i128(1))
    }
}

impl<T: FracInt> fmt::Display for Fraction<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den == T::from_i128(1) {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

impl<T: FracInt> Ord for Fraction<T> {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.num.to_i128() * other.den.to_i128()).cmp(&(other.num.to_i128() * self.den.to_i128()))
    }
}

impl<T: FracInt> PartialOrd for Fraction<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T: FracInt> Neg for Fraction<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            num: T::from_i128(-self.num.to_i128()),
            den: self.den,
        }
    }
}

impl<T: FracInt> Add for Fraction<T> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        let (a, b) = (self.num.to_i128(), self.den.to_i128());
        let (c, d) = (rhs.num.to_i128(), rhs.den.to_i128());
        let g = gcd_i128(b, d);
        Self::from_i128_pair(a * (d / g) + c * (b / g), (b / g) * d)
    }
}

impl<T: FracInt> Sub for Fraction<T> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl<T: FracInt> Mul for Fraction<T> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        let (a, b) = (self.num.to_i128(), self.den.to_i128());
        let (c, d) = (rhs.num.to_i128(), rhs.den.to_i128());
        let g1 = gcd_i128(a, d);
        let g2 = gcd_i128(c, b);
        Self::from_i128_pair((a / g1) * (c / g2), (b / g2) * (d / g1))
    }
}

impl<T: FracInt> Div for Fraction<T> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        assert!(rhs.num.to_i128() != 0, "division by zero");
        self * Self::from_i128_pair(rhs.den.to_i128(), rhs.num.to_i128())
    }
}

impl<T: FracInt> AddAssign for Fraction<T> {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}
impl<T: FracInt> SubAssign for Fraction<T> {
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}
impl<T: FracInt> MulAssign for Fraction<T> {
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}
impl<T: FracInt> DivAssign for Fraction<T> {
    fn div_assign(&mut self, rhs: Self) {
        *self = *self / rhs;
    }
}

impl<T: FracInt> Ring for Fraction<T> {
    fn zero() -> Self {
        Self::from_i128_pair(0, 1)
    }
    fn one() -> Self {
        Self::from_i128_pair(1, 1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::math::field::Field;

    #[test]
    fn arithmetic_and_order() {
        let a = Fraction::new(-6i64, -9);
        assert_eq!((a.num, a.den), (2, 3));
        let b = Fraction::new(3i64, -4);
        assert_eq!(a + b, Fraction::new(-1, 12));
        assert_eq!(a - b, Fraction::new(17, 12));
        assert_eq!(a * b, Fraction::new(-1, 2));
        assert_eq!(a / b, Fraction::new(-8, 9));
        assert_eq!(a.inv(), Fraction::new(3, 2));
        assert!(b < a);
        assert_eq!(Fraction::new(0i64, -5), Fraction::zero());
    }
}
