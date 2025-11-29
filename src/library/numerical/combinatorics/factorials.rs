use crate::library::math::{field::Field, sequence::Sequence};


pub struct Factorial<T: Field> {
    fact: Vec<T>,
    inv_fact: Vec<T>,
}

impl<T: Field + Sequence> Factorial<T> {
    pub fn new(n: usize) -> Self {
        let mut fact = vec![T::zero(); n + 1];
        let mut inv_fact = vec![T::zero(); n + 1];
        fact[0] = T::one();
        for i in 1..=n {
            fact[i] = fact[i - 1].clone() * T::try_from(i).unwrap();
        }
        inv_fact[n] = T::one() / fact[n].clone();
        for i in (1..=n).rev() {
            inv_fact[i - 1] = inv_fact[i].clone() * T::try_from(i).unwrap();
        }
        Self { fact, inv_fact }
    }

    pub fn factorial(&self, n: usize) -> T {
        self.fact[n].clone()
    }

    pub fn inv_factorial(&self, n: usize) -> T {
        self.inv_fact[n].clone()
    }

    pub fn binomial(&self, n: usize, k: usize) -> T {
        if k > n {
            return T::zero();
        }
        self.fact[n].clone() * self.inv_fact[k].clone() * self.inv_fact[n - k].clone()
    }

}
