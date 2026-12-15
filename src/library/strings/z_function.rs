/// Z-array on byte slice `s`: `z[i]` is the LCP length of `s` and `s[i..]` (`z[0] = 0`).
/// 0-indexed, O(n); returns empty for empty `s` and treats `z[0]` as `0` (not `s.len()`).
pub fn z_function(s: &[u8]) -> Vec<usize> {
    let n = s.len();
    let mut z = vec![0; n];
    let (mut l, mut r) = (0, 0);
    for i in 1..n {
        if i < r {
            z[i] = (r - i).min(z[i - l]);
        }
        while i + z[i] < n && s[z[i]] == s[i + z[i]] {
            z[i] += 1;
        }
        if i + z[i] > r {
            l = i;
            r = i + z[i];
        }
    }
    z
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn z_brute(s: &[u8]) -> Vec<usize> {
        let n = s.len();
        let mut z = vec![0; n];
        for i in 1..n {
            let mut k = 0;
            while i + k < n && s[k] == s[i + k] {
                k += 1;
            }
            z[i] = k;
        }
        z
    }

    #[test]
    fn unit_z_function() {
        assert_eq!(z_function(b""), Vec::<usize>::new());
        assert_eq!(z_function(b"a"), vec![0]);
        assert_eq!(z_function(b"aaaaa"), vec![0, 4, 3, 2, 1]);
        assert_eq!(z_function(b"abacaba"), vec![0, 0, 1, 0, 3, 0, 1]);
        assert_eq!(z_function(b"aaabaab"), vec![0, 2, 1, 0, 2, 1, 0]);
    }

    #[test]
    fn random_z_function() {
        let mut rng = StdRng::seed_from_u64(101);
        for _ in 0..500 {
            let n = rng.gen_range(0..=60);
            let alpha = rng.gen_range(1..=4) as u8;
            let s: Vec<u8> = (0..n).map(|_| b'a' + rng.gen_range(0..alpha)).collect();
            assert_eq!(z_function(&s), z_brute(&s));
        }
    }
}
