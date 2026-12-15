use std::ops::Range;

/// Duval's O(n) Lyndon factorization of byte slice `s` into non-increasing Lyndon words `w_1 >= w_2 >= ... >= w_k`.
/// Returns half-open `Range<usize>` slices partitioning `0..s.len()` (empty for empty `s`).
pub fn duval(s: &[u8]) -> Vec<Range<usize>> {
    let n = s.len();
    let mut res = Vec::new();
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        let mut k = i;
        while j < n && s[k] <= s[j] {
            if s[k] < s[j] {
                k = i;
            } else {
                k += 1;
            }
            j += 1;
        }
        let period = j - k;
        while i <= k {
            res.push(i..i + period);
            i += period;
        }
    }
    res
}

/// O(n) time, O(1) space starting index of a lexicographically smallest cyclic rotation of `s` (0 if empty).
pub fn min_rotation(s: &[u8]) -> usize {
    let n = s.len();
    if n <= 1 {
        return 0;
    }
    let mut i = 0;
    let mut ans = 0;
    while i < n {
        let mut j = i + 1;
        let mut k = i;
        while j < 2 * n && s[k % n] <= s[j % n] {
            if s[k % n] < s[j % n] {
                k = i;
            } else {
                k += 1;
            }
            j += 1;
        }
        let period = j - k;
        while i <= k {
            if i < n {
                ans = i;
            }
            i += period;
        }
    }
    ans
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn is_lyndon(w: &[u8]) -> bool {
        !w.is_empty() && (1..w.len()).all(|i| w < &w[i..])
    }

    #[test]
    fn unit_lyndon() {
        assert_eq!(duval(b""), Vec::<Range<usize>>::new());
        assert_eq!(min_rotation(b""), 0);
        assert_eq!(min_rotation(b"a"), 0);

        let ranges = duval(b"abacaba");
        let words: Vec<&[u8]> = ranges.iter().map(|r| &b"abacaba"[r.clone()]).collect();
        assert_eq!(words, vec![b"abac".as_slice(), b"ab", b"a"]);

        assert_eq!(min_rotation(b"bba"), 2);
        assert_eq!(min_rotation(b"ababa"), 4);
        assert_eq!(min_rotation(b"aabaa"), 3);
    }

    #[test]
    fn random_lyndon() {
        let mut rng = StdRng::seed_from_u64(606);
        for _ in 0..500 {
            let n = rng.gen_range(0..=50);
            let alpha = rng.gen_range(1..=4) as u8;
            let s: Vec<u8> = (0..n).map(|_| b'a' + rng.gen_range(0..alpha)).collect();

            let ranges = duval(&s);
            let mut pos = 0;
            for r in &ranges {
                assert_eq!(r.start, pos);
                assert!(r.end > r.start);
                assert!(is_lyndon(&s[r.clone()]));
                pos = r.end;
            }
            assert_eq!(pos, n);
            for w in ranges.windows(2) {
                assert!(s[w[0].clone()] >= s[w[1].clone()]);
            }

            let rot_idx = min_rotation(&s);
            if n == 0 {
                assert_eq!(rot_idx, 0);
            } else {
                let mut best = s.clone();
                for start in 1..n {
                    let cand: Vec<u8> = (0..n).map(|k| s[(start + k) % n]).collect();
                    if cand < best {
                        best = cand;
                    }
                }
                let got: Vec<u8> = (0..n).map(|k| s[(rot_idx + k) % n]).collect();
                assert_eq!(got, best);
            }
        }
    }
}
