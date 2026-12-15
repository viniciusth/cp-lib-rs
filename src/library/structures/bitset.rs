/// Fixed-length bitset backed by `Vec<u64>`, 0-indexed over `[0, n)`.
/// Maintains the invariant that all unused trailing bits at indices `>= n` remain 0.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BitSet {
    n: usize,
    words: Vec<u64>,
}

impl BitSet {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            words: vec![0; n.div_ceil(64)],
        }
    }

    pub fn len(&self) -> usize {
        self.n
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    fn trim(&mut self) {
        let rem = self.n & 63;
        if rem != 0 {
            if let Some(last) = self.words.last_mut() {
                *last &= (1u64 << rem) - 1;
            }
        }
    }

    pub fn set(&mut self, i: usize) {
        assert!(i < self.n, "bit index {i} out of bounds for len {}", self.n);
        self.words[i >> 6] |= 1u64 << (i & 63);
    }

    pub fn reset(&mut self, i: usize) {
        assert!(i < self.n, "bit index {i} out of bounds for len {}", self.n);
        self.words[i >> 6] &= !(1u64 << (i & 63));
    }

    pub fn get(&self, i: usize) -> bool {
        assert!(i < self.n, "bit index {i} out of bounds for len {}", self.n);
        (self.words[i >> 6] >> (i & 63)) & 1 != 0
    }

    pub fn count_ones(&self) -> usize {
        self.words.iter().map(|w| w.count_ones() as usize).sum()
    }

    pub fn first_set(&self) -> Option<usize> {
        for (idx, &w) in self.words.iter().enumerate() {
            if w != 0 {
                return Some((idx << 6) + w.trailing_zeros() as usize);
            }
        }
        None
    }

    /// Shifts bits toward higher indices (`i -> i + k`), discarding bits shifted past `n - 1`.
    pub fn shl_assign(&mut self, k: usize) {
        if k == 0 || self.words.is_empty() {
            return;
        }
        if k >= self.n {
            self.words.fill(0);
            return;
        }
        let word_shift = k >> 6;
        let bit_shift = k & 63;
        let len = self.words.len();
        if bit_shift == 0 {
            for i in (word_shift..len).rev() {
                self.words[i] = self.words[i - word_shift];
            }
        } else {
            for i in (word_shift + 1..len).rev() {
                self.words[i] = (self.words[i - word_shift] << bit_shift)
                    | (self.words[i - word_shift - 1] >> (64 - bit_shift));
            }
            self.words[word_shift] = self.words[0] << bit_shift;
        }
        self.words[..word_shift].fill(0);
        self.trim();
    }

    /// Shifts bits toward lower indices (`i -> i - k`).
    pub fn shr_assign(&mut self, k: usize) {
        if k == 0 || self.words.is_empty() {
            return;
        }
        if k >= self.n {
            self.words.fill(0);
            return;
        }
        let word_shift = k >> 6;
        let bit_shift = k & 63;
        let len = self.words.len();
        if bit_shift == 0 {
            for i in 0..len - word_shift {
                self.words[i] = self.words[i + word_shift];
            }
        } else {
            for i in 0..len - word_shift - 1 {
                self.words[i] = (self.words[i + word_shift] >> bit_shift)
                    | (self.words[i + word_shift + 1] << (64 - bit_shift));
            }
            self.words[len - word_shift - 1] = self.words[len - 1] >> bit_shift;
        }
        self.words[len - word_shift..].fill(0);
    }

    pub fn or_assign(&mut self, other: &Self) {
        assert_eq!(self.n, other.n);
        for (a, &b) in self.words.iter_mut().zip(&other.words) {
            *a |= b;
        }
    }

    pub fn and_assign(&mut self, other: &Self) {
        assert_eq!(self.n, other.n);
        for (a, &b) in self.words.iter_mut().zip(&other.words) {
            *a &= b;
        }
    }

    pub fn xor_assign(&mut self, other: &Self) {
        assert_eq!(self.n, other.n);
        for (a, &b) in self.words.iter_mut().zip(&other.words) {
            *a ^= b;
        }
    }

    pub fn shl(&self, k: usize) -> BitSet {
        let mut res = self.clone();
        res.shl_assign(k);
        res
    }

    pub fn shr(&self, k: usize) -> BitSet {
        let mut res = self.clone();
        res.shr_assign(k);
        res
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn random_vs_bool_vec() {
        let mut seed = 0x7654_3210_fedc_ba98u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };

        for n in [0, 1, 63, 64, 65, 130, 192, 200] {
            let mut bs = BitSet::new(n);
            let mut brute = vec![false; n];

            let check = |bs: &BitSet, brute: &[bool]| {
                assert_eq!(bs.len(), brute.len());
                assert_eq!(bs.count_ones(), brute.iter().filter(|&&b| b).count());
                assert_eq!(bs.first_set(), brute.iter().position(|&b| b));
                for (i, &b) in brute.iter().enumerate() {
                    assert_eq!(bs.get(i), b);
                }
                if let Some(&last) = bs.words.last() {
                    if n % 64 != 0 {
                        assert_eq!(last >> (n % 64), 0);
                    }
                }
            };

            check(&bs, &brute);
            if n == 0 {
                bs.shl_assign(5);
                bs.shr_assign(5);
                check(&bs, &brute);
                continue;
            }

            for _ in 0..300 {
                match next() % 8 {
                    0 => {
                        let i = (next() as usize) % n;
                        bs.set(i);
                        brute[i] = true;
                    }
                    1 => {
                        let i = (next() as usize) % n;
                        bs.reset(i);
                        brute[i] = false;
                    }
                    2 => {
                        let k = (next() as usize) % (n + 70);
                        let shifted = bs.shl(k);
                        bs.shl_assign(k);
                        assert_eq!(shifted, bs);
                        let mut nb = vec![false; n];
                        for i in 0..n {
                            if i + k < n {
                                nb[i + k] = brute[i];
                            }
                        }
                        brute = nb;
                    }
                    3 => {
                        let k = (next() as usize) % (n + 70);
                        let shifted = bs.shr(k);
                        bs.shr_assign(k);
                        assert_eq!(shifted, bs);
                        let mut nb = vec![false; n];
                        for i in k..n {
                            nb[i - k] = brute[i];
                        }
                        brute = nb;
                    }
                    op => {
                        let mut other = BitSet::new(n);
                        let mut ob = vec![false; n];
                        for i in 0..n {
                            if next() % 2 == 0 {
                                other.set(i);
                                ob[i] = true;
                            }
                        }
                        match op {
                            4 => {
                                bs.or_assign(&other);
                                for i in 0..n {
                                    brute[i] |= ob[i];
                                }
                            }
                            5 => {
                                bs.and_assign(&other);
                                for i in 0..n {
                                    brute[i] &= ob[i];
                                }
                            }
                            _ => {
                                bs.xor_assign(&other);
                                for i in 0..n {
                                    brute[i] ^= ob[i];
                                }
                            }
                        }
                    }
                }
                check(&bs, &brute);
            }
        }
    }
}
