/// Manacher's palindrome radii on byte slice `s` in O(n), 0-indexed.
/// Returns `(odd, even)` where:
/// - `odd[i] >= 1`: half-length of longest odd palindrome at `i`, covering `s[i + 1 - odd[i] .. i + odd[i]]` (length `2 * odd[i] - 1`).
/// - `even[i] >= 0`: half-length of longest even palindrome centered between `i - 1` and `i`, covering `s[i - even[i] .. i + even[i]]` (length `2 * even[i]`, `even[0] == 0`).
pub fn manacher(s: &[u8]) -> (Vec<usize>, Vec<usize>) {
    let n = s.len();
    let mut odd = vec![0; n];
    let (mut l, mut r) = (0isize, -1isize);
    for i in 0..n {
        let mut k = if (i as isize) > r {
            1
        } else {
            odd[(l + r - i as isize) as usize].min((r - i as isize + 1) as usize)
        };
        while i >= k && i + k < n && s[i - k] == s[i + k] {
            k += 1;
        }
        odd[i] = k;
        if i as isize + k as isize - 1 > r {
            l = i as isize - k as isize + 1;
            r = i as isize + k as isize - 1;
        }
    }

    let mut even = vec![0; n];
    let (mut l, mut r) = (0isize, -1isize);
    for i in 0..n {
        let mut k = if (i as isize) > r {
            0
        } else {
            even[(l + r - i as isize + 1) as usize].min((r - i as isize + 1) as usize)
        };
        while i >= k + 1 && i + k < n && s[i - k - 1] == s[i + k] {
            k += 1;
        }
        even[i] = k;
        if i as isize + k as isize - 1 > r {
            l = i as isize - k as isize;
            r = i as isize + k as isize - 1;
        }
    }

    (odd, even)
}

/// Returns half-open `[l, r)` range of a longest palindromic substring of `s` (`(0, 0)` if empty).
pub fn longest_palindrome(s: &[u8]) -> (usize, usize) {
    if s.is_empty() {
        return (0, 0);
    }
    let (odd, even) = manacher(s);
    let (mut best_l, mut best_r) = (0, 1);
    for (i, &k) in odd.iter().enumerate() {
        let l = i + 1 - k;
        let r = i + k;
        if r - l > best_r - best_l {
            best_l = l;
            best_r = r;
        }
    }
    for (i, &k) in even.iter().enumerate() {
        let l = i - k;
        let r = i + k;
        if r - l > best_r - best_l {
            best_l = l;
            best_r = r;
        }
    }
    (best_l, best_r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn manacher_brute(s: &[u8]) -> (Vec<usize>, Vec<usize>) {
        let n = s.len();
        let mut odd = vec![1; n];
        let mut even = vec![0; n];
        for i in 0..n {
            let mut k = 1;
            while i >= k && i + k < n && s[i - k] == s[i + k] {
                k += 1;
            }
            odd[i] = k;
            let mut k = 0;
            while i >= k + 1 && i + k < n && s[i - k - 1] == s[i + k] {
                k += 1;
            }
            even[i] = k;
        }
        (odd, even)
    }

    fn is_pal(s: &[u8]) -> bool {
        s.iter().eq(s.iter().rev())
    }

    #[test]
    fn unit_manacher() {
        assert_eq!(manacher(b""), (vec![], vec![]));
        assert_eq!(longest_palindrome(b""), (0, 0));

        assert_eq!(manacher(b"a"), (vec![1], vec![0]));
        assert_eq!(longest_palindrome(b"a"), (0, 1));

        assert_eq!(manacher(b"abba"), (vec![1, 1, 1, 1], vec![0, 0, 2, 0]));
        assert_eq!(longest_palindrome(b"abba"), (0, 4));

        assert_eq!(
            manacher(b"abacaba"),
            (vec![1, 2, 1, 4, 1, 2, 1], vec![0; 7])
        );
        assert_eq!(longest_palindrome(b"abacaba"), (0, 7));
    }

    #[test]
    fn random_manacher() {
        let mut rng = StdRng::seed_from_u64(202);
        for _ in 0..500 {
            let n = rng.gen_range(0..=60);
            let alpha = rng.gen_range(1..=4) as u8;
            let s: Vec<u8> = (0..n).map(|_| b'a' + rng.gen_range(0..alpha)).collect();
            assert_eq!(manacher(&s), manacher_brute(&s));

            let (l, r) = longest_palindrome(&s);
            assert!(is_pal(&s[l..r]));
            let mut max_len = 0;
            for a in 0..n {
                for b in a + 1..=n {
                    if is_pal(&s[a..b]) {
                        max_len = max_len.max(b - a);
                    }
                }
            }
            assert_eq!(r - l, max_len);
        }
    }
}
