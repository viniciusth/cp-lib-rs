use std::ops::Div;

use crate::library::math::ring::Ring;

pub trait Field: Ring + Div<Output = Self> {}

impl<T> Field for T where T: Ring + Div<Output = T> {}
