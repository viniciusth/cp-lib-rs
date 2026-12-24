use std::{
    num::ParseIntError,
    ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Sub, SubAssign},
    str::FromStr,
};

use crate::library::math::ring::Ring;

/// Fixed-modulus integer in `[0, MOD)`. `inv()` and `/` use Fermat's little theorem and require prime `MOD` and non-zero divisor.
#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Debug, Default)]
pub struct ModInt<const MOD: u32>(pub u32);

impl<const MOD: u32> ModInt<MOD> {
    pub fn new(x: u32) -> Self {
        Self(x % MOD)
    }

    pub fn pow(self, mut e: u32) -> Self {
        let mut res = Self::new(1);
        let mut cur = self;
        while e > 0 {
            if e & 1 == 1 {
                res *= cur;
            }
            cur *= cur;
            e >>= 1;
        }
        res
    }

    pub fn inv(self) -> Self {
        self.pow(MOD - 2)
    }
}

impl<const MOD: u32> std::fmt::Display for ModInt<MOD> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0 as i64)
    }
}

impl<const MOD: u32> FromStr for ModInt<MOD> {
    type Err = ParseIntError;

    /// Parses an `i64` and reduces it modulo `MOD`.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        s.parse::<i64>().map(Self::from)
    }
}

impl<const MOD: u32> MulAssign for ModInt<MOD> {
    fn mul_assign(&mut self, rhs: Self) {
        self.0 = (self.0 as u64 * rhs.0 as u64 % MOD as u64) as u32;
    }
}

impl<const MOD: u32> AddAssign for ModInt<MOD> {
    fn add_assign(&mut self, rhs: Self) {
        let x = self.0 as u64 + rhs.0 as u64;
        if x >= MOD as u64 {
            self.0 = (x - MOD as u64) as u32;
        } else {
            self.0 = x as u32;
        }
    }
}

impl<const MOD: u32> SubAssign for ModInt<MOD> {
    fn sub_assign(&mut self, rhs: Self) {
        if self.0 >= rhs.0 {
            self.0 -= rhs.0;
        } else {
            self.0 = MOD - (rhs.0 - self.0);
        }
    }
}

impl<const MOD: u32> DivAssign for ModInt<MOD> {
    fn div_assign(&mut self, rhs: Self) {
        *self *= rhs.inv();
    }
}

// Derive binary operators from the core assignment operators, and forward
// integer operands through From so normalization is defined in one place.
macro_rules! impl_ops {
    ($op:ident, $method:ident, $assign:ident, $assign_method:ident; $($rhs:ty),*) => {
        impl<const MOD: u32> $op for ModInt<MOD> {
            type Output = Self;

            fn $method(mut self, rhs: Self) -> Self {
                self.$assign_method(rhs);
                self
            }
        }

        $(
            impl<const MOD: u32> $op<$rhs> for ModInt<MOD> {
                type Output = Self;

                fn $method(self, rhs: $rhs) -> Self {
                    self.$method(Self::from(rhs))
                }
            }

            impl<const MOD: u32> $assign<$rhs> for ModInt<MOD> {
                fn $assign_method(&mut self, rhs: $rhs) {
                    self.$assign_method(Self::from(rhs));
                }
            }
        )*
    };
}

impl_ops!(Add, add, AddAssign, add_assign; i32, usize);
impl_ops!(Sub, sub, SubAssign, sub_assign; i32, usize);
impl_ops!(Mul, mul, MulAssign, mul_assign; i32, usize);
impl_ops!(Div, div, DivAssign, div_assign; i32, usize);

macro_rules! impl_from {
    ($wide:ty; $($from:ty),*) => {
        $(
            impl<const MOD: u32> From<$from> for ModInt<MOD> {
                fn from(x: $from) -> Self {
                    Self((x as $wide).rem_euclid(MOD as $wide) as u32)
                }
            }
        )*
    };
}

impl_from!(i64; i32, i64);
impl_from!(u64; u32, u64, usize);

impl<const MOD: u32> Ring for ModInt<MOD> {
    fn zero() -> Self {
        Self::new(0)
    }

    fn one() -> Self {
        Self::new(1)
    }
}

impl<const MOD: u32> std::ops::Neg for ModInt<MOD> {
    type Output = Self;

    fn neg(self) -> Self::Output {
        if self.0 == 0 {
            Self::new(0)
        } else {
            Self::new(MOD - self.0)
        }
    }
}

impl<const MOD: u32> std::iter::Sum for ModInt<MOD> {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(ModInt::<MOD>::zero(), |acc, x| acc + x)
    }
}
