/// Linear basis over GF(2) for 0-indexed bits `0..MAX_BITS` (`MAX_BITS <= 64`).
/// Invariant: `basis[i]` is `0` or has highest set bit `i`.
#[derive(Clone, Debug)]
pub struct XorBasis<const MAX_BITS: usize> {
    pub basis: Vec<u64>,
    pub sz: usize,
}

impl<const MAX_BITS: usize> Default for XorBasis<MAX_BITS> {
    fn default() -> Self {
        Self::new()
    }
}

impl<const MAX_BITS: usize> XorBasis<MAX_BITS> {
    pub fn new() -> Self {
        assert!(MAX_BITS <= 64, "MAX_BITS must be <= 64");
        Self {
            basis: vec![0; MAX_BITS],
            sz: 0,
        }
    }

    /// Inserts `x` into the basis (uses bits `0..MAX_BITS`).
    pub fn insert(&mut self, mut x: u64) {
        for i in (0..MAX_BITS).rev() {
            if (x >> i & 1) == 0 {
                continue;
            }
            if self.basis[i] == 0 {
                self.basis[i] = x;
                self.sz += 1;
                return;
            }
            x ^= self.basis[i];
        }
    }

    /// Returns `true` iff `x` can be represented as an XOR of inserted elements.
    pub fn can_represent(&self, mut x: u64) -> bool {
        for i in (0..MAX_BITS).rev() {
            if (x >> i & 1) != 0 {
                if self.basis[i] == 0 {
                    return false;
                }
                x ^= self.basis[i];
            }
        }
        x == 0
    }

    /// Maximum XOR of any subset of inserted elements.
    pub fn max_xor(&self) -> u64 {
        self.max_xor_with(0)
    }

    /// Maximum value of `x ^ s` over all `s` in the span.
    pub fn max_xor_with(&self, mut x: u64) -> u64 {
        for i in (0..MAX_BITS).rev() {
            if self.basis[i] != 0 {
                x = x.max(x ^ self.basis[i]);
            }
        }
        x
    }

    /// 0-indexed `k`-th smallest XOR subset in `0..2^sz`, or `None` if `k >= 2^sz`.
    pub fn kth_xor(&self, mut k: u64) -> Option<u64> {
        if self.sz < 64 && k >= (1u64 << self.sz) {
            return None;
        }
        let mut res = 0u64;
        let mut rem = self.sz;
        for i in (0..MAX_BITS).rev() {
            if self.basis[i] == 0 {
                continue;
            }
            rem -= 1;
            let half = 1u64 << rem;
            if k >= half {
                k -= half;
                if (res >> i & 1) == 0 {
                    res ^= self.basis[i];
                }
            } else if (res >> i & 1) != 0 {
                res ^= self.basis[i];
            }
        }
        Some(res)
    }

    /// Inserts all basis vectors from `other` into `self`.
    pub fn merge(&mut self, other: &Self) {
        for &x in &other.basis {
            if x != 0 {
                self.insert(x);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::BTreeSet;

    fn span_brute(nums: &[u64]) -> BTreeSet<u64> {
        let mut set = BTreeSet::new();
        set.insert(0);
        for &x in nums {
            let cur: Vec<u64> = set.iter().copied().collect();
            for v in cur {
                set.insert(v ^ x);
            }
        }
        set
    }

    #[test]
    fn xor_basis_vs_brute() {
        let mut rng = StdRng::seed_from_u64(77);
        const BITS: usize = 10;
        let mask = (1u64 << BITS) - 1;

        for _ in 0..150 {
            let n = rng.gen_range(0..15);
            let mut nums = Vec::with_capacity(n);
            let mut basis = XorBasis::<BITS>::new();
            for _ in 0..n {
                let x = rng.gen::<u64>() & mask;
                nums.push(x);
                basis.insert(x);
            }

            let span = span_brute(&nums);
            assert_eq!(1usize << basis.sz, span.len());

            // can_represent
            for &v in &span {
                assert!(basis.can_represent(v));
            }
            for _ in 0..30 {
                let q = rng.gen::<u64>() & ((1u64 << (BITS + 2)) - 1);
                assert_eq!(basis.can_represent(q), span.contains(&q));
            }

            // max_xor & max_xor_with
            let expected_max = *span.iter().max().unwrap();
            assert_eq!(basis.max_xor(), expected_max);
            for _ in 0..20 {
                let q = rng.gen::<u64>() & ((1u64 << (BITS + 2)) - 1);
                let expected = span.iter().map(|&v| v ^ q).max().unwrap();
                assert_eq!(basis.max_xor_with(q), expected);
            }

            // kth_xor
            let sorted: Vec<u64> = span.iter().copied().collect();
            for (k, &expected) in sorted.iter().enumerate() {
                assert_eq!(basis.kth_xor(k as u64), Some(expected));
            }
            assert_eq!(basis.kth_xor(sorted.len() as u64), None);
        }
    }

    #[test]
    fn xor_basis_merge_vs_brute() {
        let mut rng = StdRng::seed_from_u64(88);
        const BITS: usize = 12;
        let mask = (1u64 << BITS) - 1;

        for _ in 0..100 {
            let (n1, n2) = (rng.gen_range(0..10), rng.gen_range(0..10));
            let mut a = XorBasis::<BITS>::new();
            let mut b = XorBasis::<BITS>::new();
            let mut all = Vec::new();
            for _ in 0..n1 {
                let x = rng.gen::<u64>() & mask;
                a.insert(x);
                all.push(x);
            }
            for _ in 0..n2 {
                let x = rng.gen::<u64>() & mask;
                b.insert(x);
                all.push(x);
            }
            a.merge(&b);
            let span = span_brute(&all);
            assert_eq!(1usize << a.sz, span.len());
            assert_eq!(a.max_xor(), *span.iter().max().unwrap());
            for (k, &v) in span.iter().enumerate() {
                assert_eq!(a.kth_xor(k as u64), Some(v));
            }
        }
    }

    #[test]
    fn xor_basis_64_bits_edge_cases() {
        let mut b = XorBasis::<64>::new();
        for bit in 0..64 {
            b.insert(1u64 << bit);
        }
        assert_eq!(b.sz, 64);
        assert_eq!(b.max_xor(), u64::MAX);
        assert_eq!(b.kth_xor(0), Some(0));
        assert_eq!(b.kth_xor(u64::MAX), Some(u64::MAX));
        assert_eq!(b.kth_xor(123456789012345), Some(123456789012345));
        assert!(b.can_represent(0xDEAD_BEEF_CAFE_BABE));
    }
}
