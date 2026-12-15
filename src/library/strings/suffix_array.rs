use crate::library::structures::sparse_table::SparseTable;

/// Suffix array over arbitrary byte slice `s` via O(n log n) prefix doubling + Kasai LCP + O(1) RMQ.
/// 0-indexed: `sa[i]` is the i-th suffix in sorted order, `rk[pos]` is its rank,
/// and `lcp[i] = LCP(sa[i], sa[i + 1])` has length `n.saturating_sub(1)`.
#[derive(Clone)]
pub struct SuffixArray {
    pub sa: Vec<usize>,
    pub rk: Vec<usize>,
    pub lcp: Vec<usize>,
    rmq: SparseTable<usize>,
}

impl SuffixArray {
    pub fn new(s: &[u8]) -> Self {
        let n = s.len();
        if n == 0 {
            return Self {
                sa: Vec::new(),
                rk: Vec::new(),
                lcp: Vec::new(),
                rmq: SparseTable::new(Vec::new()),
            };
        }

        // Virtual sentinel at index n with value 0; bytes shifted by +1 so 0u8 is handled cleanly.
        let m = n + 1;
        let alpha = m.max(257);
        let mut sa = vec![0; m];
        let mut c = vec![0; m];
        let mut cnt = vec![0; alpha];

        for i in 0..m {
            let val = if i < n { s[i] as usize + 1 } else { 0 };
            c[i] = val;
            cnt[val] += 1;
        }
        for i in 1..257 {
            cnt[i] += cnt[i - 1];
        }
        for i in (0..m).rev() {
            let val = c[i];
            cnt[val] -= 1;
            sa[cnt[val]] = i;
        }

        let mut rk_cur = vec![0; m];
        let mut classes = 0;
        for i in 1..m {
            if c[sa[i]] != c[sa[i - 1]] {
                classes += 1;
            }
            rk_cur[sa[i]] = classes;
        }
        c = rk_cur;

        let mut pn = vec![0; m];
        let mut cn = vec![0; m];
        let mut k = 1;
        while k < m && classes + 1 < m {
            for i in 0..m {
                pn[i] = (sa[i] + m - k) % m;
            }
            cnt[..=classes].fill(0);
            for &x in &pn {
                cnt[c[x]] += 1;
            }
            for i in 1..=classes {
                cnt[i] += cnt[i - 1];
            }
            for &x in pn.iter().rev() {
                let cls = c[x];
                cnt[cls] -= 1;
                sa[cnt[cls]] = x;
            }

            cn[sa[0]] = 0;
            classes = 0;
            for i in 1..m {
                let cur = (c[sa[i]], c[(sa[i] + k) % m]);
                let prev = (c[sa[i - 1]], c[(sa[i - 1] + k) % m]);
                if cur != prev {
                    classes += 1;
                }
                cn[sa[i]] = classes;
            }
            std::mem::swap(&mut c, &mut cn);
            k <<= 1;
        }

        sa.remove(0);
        let mut rk = vec![0; n];
        for (i, &pos) in sa.iter().enumerate() {
            rk[pos] = i;
        }

        let mut lcp = vec![0; n - 1];
        let mut h = 0usize;
        for i in 0..n {
            if rk[i] + 1 == n {
                h = 0;
                continue;
            }
            let j = sa[rk[i] + 1];
            while i + h < n && j + h < n && s[i + h] == s[j + h] {
                h += 1;
            }
            lcp[rk[i]] = h;
            h = h.saturating_sub(1);
        }

        let rmq = SparseTable::new(lcp.clone());
        Self { sa, rk, lcp, rmq }
    }

    /// O(1) LCP of suffixes starting at original string indices `i` and `j`.
    pub fn lcp_query(&self, i: usize, j: usize) -> usize {
        let n = self.sa.len();
        assert!(i < n && j < n, "suffix index out of bounds");
        if i == j {
            return n - i;
        }
        let (mut l, mut r) = (self.rk[i], self.rk[j]);
        if l > r {
            std::mem::swap(&mut l, &mut r);
        }
        self.rmq.query(l, r - 1)
    }

    /// Counts distinct non-empty substrings in O(n).
    pub fn count_distinct_substrings(&self) -> u64 {
        let n = self.sa.len() as u64;
        let lcp_sum: u64 = self.lcp.iter().map(|&x| x as u64).sum();
        n * (n + 1) / 2 - lcp_sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::HashSet;

    #[test]
    fn unit_suffix_array() {
        let empty = SuffixArray::new(b"");
        assert!(empty.sa.is_empty());
        assert!(empty.rk.is_empty());
        assert!(empty.lcp.is_empty());
        assert_eq!(empty.count_distinct_substrings(), 0);

        let one = SuffixArray::new(b"x");
        assert_eq!(one.sa, vec![0]);
        assert_eq!(one.rk, vec![0]);
        assert!(one.lcp.is_empty());
        assert_eq!(one.lcp_query(0, 0), 1);
        assert_eq!(one.count_distinct_substrings(), 1);

        let sa = SuffixArray::new(b"banana");
        assert_eq!(sa.sa, vec![5, 3, 1, 0, 4, 2]);
        assert_eq!(sa.lcp, vec![1, 3, 0, 0, 2]);
        assert_eq!(sa.lcp_query(1, 3), 3);
        assert_eq!(sa.lcp_query(0, 2), 0);
        assert_eq!(sa.count_distinct_substrings(), 15);

        // Includes 0u8 and 255u8 bytes.
        let bin = SuffixArray::new(&[0, 255, 0]);
        assert_eq!(bin.sa, vec![2, 0, 1]);
        assert_eq!(bin.lcp, vec![1, 0]);
        assert_eq!(bin.count_distinct_substrings(), 5);
    }

    #[test]
    fn random_suffix_array() {
        let mut rng = StdRng::seed_from_u64(303);
        for _ in 0..250 {
            let n = rng.gen_range(1..=45);
            let alpha = rng.gen_range(1..=4) as u8;
            let s: Vec<u8> = (0..n).map(|_| b'a' + rng.gen_range(0..alpha)).collect();
            let sa = SuffixArray::new(&s);

            let mut expected_sa: Vec<usize> = (0..n).collect();
            expected_sa.sort_by(|&a, &b| s[a..].cmp(&s[b..]));
            assert_eq!(sa.sa, expected_sa);

            for (idx, &pos) in sa.sa.iter().enumerate() {
                assert_eq!(sa.rk[pos], idx);
            }

            for i in 0..n {
                for j in 0..n {
                    let mut k = 0;
                    while i + k < n && j + k < n && s[i + k] == s[j + k] {
                        k += 1;
                    }
                    assert_eq!(sa.lcp_query(i, j), k);
                }
            }

            let mut set = HashSet::new();
            for l in 0..n {
                for r in l + 1..=n {
                    set.insert(&s[l..r]);
                }
            }
            assert_eq!(sa.count_distinct_substrings(), set.len() as u64);
        }
    }
}
