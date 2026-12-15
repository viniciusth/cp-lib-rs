use core::fmt;
use std::ops::{Add, Mul, Neg, Sub};

pub trait Ring:
    Sized
    + Clone
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
    + fmt::Debug
    + fmt::Display
{
    fn zero() -> Self;
    fn one()  -> Self;

    /// Binary exponentiation: `self^e` in O(log e) multiplications.
    fn pow(&self, mut e: u64) -> Self {
        let mut res = Self::one();
        let mut cur = self.clone();
        while e > 0 {
            if e & 1 == 1 {
                res = res * cur.clone();
            }
            cur = cur.clone() * cur;
            e >>= 1;
        }
        res
    }
}

macro_rules! impl_ring_for {
    ($($t:ty),*) => {
        $(
            impl Ring for $t {
                fn zero() -> $t {
                    0 as $t
                }

                fn one() -> $t {
                    1 as $t
                }
            }
        )*
    };
}

impl_ring_for!(i32, i64, f32, f64);
