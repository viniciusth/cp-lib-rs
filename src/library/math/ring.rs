use core::fmt;
use std::ops::{Add, Mul};

pub trait Ring:
    Sized
    + Clone
    + PartialEq
    + Add<Output = Self>
    + Mul<Output = Self>
    + fmt::Debug
    + fmt::Display
{
    fn zero() -> Self;
    fn one()  -> Self;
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

impl_ring_for!(i32, i64, u32, u64, f32, f64);
