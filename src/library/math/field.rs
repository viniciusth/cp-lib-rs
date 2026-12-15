use std::ops::Div;

use crate::library::math::ring::Ring;

pub trait Field: Ring + Div<Output = Self> {
    /// Multiplicative inverse.
    fn inv(&self) -> Self {
        Self::one() / self.clone()
    }
}

impl<T> Field for T where T: Ring + Div<Output = T> {}
