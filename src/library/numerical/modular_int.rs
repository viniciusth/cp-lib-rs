use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Sub, SubAssign};

use crate::library::math::{ring::Ring};

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct ModInt<const MOD: u32>(u32);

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

impl<const MOD: u32> MulAssign for ModInt<MOD> {
    fn mul_assign(&mut self, rhs: Self) {
        self.0 = (self.0 as u64 * rhs.0 as u64 % MOD as u64) as u32;
    }
}

impl<const MOD: u32> MulAssign<i32> for ModInt<MOD> {
    fn mul_assign(&mut self, rhs: i32) {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        self.0 = (self.0 as u64 * rhs as u64 % MOD as u64) as u32;
    }
}

impl<const MOD: u32> Mul for ModInt<MOD> {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self::Output {
        Self::new(((self.0 as u64 * rhs.0 as u64) % (MOD as u64)) as u32)
    }
}

impl<const MOD: u32> Mul<i32> for ModInt<MOD> {
    type Output = Self;

    fn mul(self, rhs: i32) -> Self::Output {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        Self::new(((self.0 as u64 * rhs as u64) % (MOD as u64)) as u32)
    }
}

impl<const MOD: u32> Add for ModInt<MOD> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        let x = self.0 as u64 + rhs.0 as u64;
        if x >= MOD as u64 {
            Self::new((x - MOD as u64) as u32)
        } else {
            Self::new(x as u32)
        }
    }
}

impl<const MOD: u32> Add<i32> for ModInt<MOD> {
    type Output = Self;

    fn add(self, rhs: i32) -> Self::Output {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        let x = self.0 as u64 + rhs as u64;
        if x >= MOD as u64 {
            Self::new((x - MOD as u64) as u32)
        } else {
            Self::new(x as u32)
        }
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

impl<const MOD: u32> AddAssign<i32> for ModInt<MOD> {
    fn add_assign(&mut self, rhs: i32) {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        let x = self.0 as u64 + rhs as u64;
        if x >= MOD as u64 {
            self.0 = (x - MOD as u64) as u32;
        } else {
            self.0 = x as u32;
        }
    }
}

impl<const MOD: u32> From<u32> for ModInt<MOD> {
    fn from(x: u32) -> Self {
        Self::new(x)
    }
}

impl<const MOD: u32> From<usize> for ModInt<MOD> {
    fn from(x: usize) -> Self {
        Self::new((x % (MOD as usize)) as u32)
    }
}

impl<const MOD: u32> From<i32> for ModInt<MOD> {
    fn from(x: i32) -> Self {
        let mut x = x % (MOD as i32);
        if x < 0 {
            x += MOD as i32;
        }
        Self::new(x as u32)
    }
}

impl<const MOD: u32> From<i64> for ModInt<MOD> {
    fn from(x: i64) -> Self {
        let mut x = x % (MOD as i64);
        if x < 0 {
            x += MOD as i64;
        }
        Self::new(x as u32)
    }
}
impl<const MOD: u32> From<u64> for ModInt<MOD> {
    fn from(x: u64) -> Self {
        Self::new((x % (MOD as u64)) as u32)
    }
}

impl<const MOD: u32> Sub for ModInt<MOD> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        let x = if self.0 >= rhs.0 {
            self.0 - rhs.0
        } else {
            MOD + self.0 - rhs.0
        };
        Self::new(x)
    }
}

impl<const MOD: u32> Sub<i32> for ModInt<MOD> {
    type Output = Self;

    fn sub(self, rhs: i32) -> Self::Output {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        let rhs = rhs as u32;
        let x = if self.0 >= rhs {
            self.0 - rhs
        } else {
            MOD + self.0 - rhs
        };
        Self::new(x)
    }
}

impl<const MOD: u32> SubAssign for ModInt<MOD> {
    fn sub_assign(&mut self, rhs: Self) {
        if self.0 >= rhs.0 {
            self.0 -= rhs.0;
        } else {
            self.0 = MOD + self.0 - rhs.0;
        }
    }
}

impl<const MOD: u32> SubAssign<i32> for ModInt<MOD> {
    fn sub_assign(&mut self, rhs: i32) {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        let rhs = rhs as u32;
        if self.0 >= rhs {
            self.0 -= rhs;
        } else {
            self.0 = MOD + self.0 - rhs;
        }
    }
}

impl<const MOD: u32> Div for ModInt<MOD> {
    type Output = Self;

    fn div(self, rhs: Self) -> Self::Output {
        self * rhs.inv()
    }
}

impl<const MOD: u32> Div<i32> for ModInt<MOD> {
    type Output = Self;

    fn div(self, rhs: i32) -> Self::Output {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        self * ModInt::from(rhs).inv()
    }
}

impl<const MOD: u32> DivAssign for ModInt<MOD> {
    fn div_assign(&mut self, rhs: Self) {
        *self *= rhs.inv();
    }
}

impl<const MOD: u32> DivAssign<i32> for ModInt<MOD> {
    fn div_assign(&mut self, rhs: i32) {
        let mut rhs = rhs % (MOD as i32);
        if rhs < 0 {
            rhs += MOD as i32;
        }
        *self *= ModInt::from(rhs).inv();
    }
}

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


