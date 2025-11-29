use std::fmt::Debug;
pub trait Sequence: TryFrom<usize, Error: Debug> {}

impl<T> Sequence for T where T: TryFrom<usize, Error: Debug> {}
