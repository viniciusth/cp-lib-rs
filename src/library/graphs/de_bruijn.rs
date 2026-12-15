/// Cyclic De Bruijn sequence of length `k^n` over alphabet `0..k` (FKM algorithm).
/// Every `n`-tuple over `0..k` appears exactly once as a cyclic contiguous subarray of length `n`.
/// Returns `vec![]` if `k == 0`, and `vec![0]` if `n == 0` and `k > 0`. O(k^n).
pub fn de_bruijn(k: usize, n: usize) -> Vec<usize> {
    if k == 0 {
        return vec![];
    }
    if n == 0 {
        return vec![0];
    }
    fn db(t: usize, p: usize, k: usize, n: usize, a: &mut [usize], seq: &mut Vec<usize>) {
        if t > n {
            if n % p == 0 {
                seq.extend_from_slice(&a[1..=p]);
            }
        } else {
            a[t] = a[t - p];
            db(t + 1, p, k, n, a, seq);
            for j in (a[t - p] + 1)..k {
                a[t] = j;
                db(t + 1, t, k, n, a, seq);
            }
        }
    }
    let mut a = vec![0usize; n + 1];
    let mut seq = Vec::with_capacity(k.pow(n as u32));
    db(1, 1, k, n, &mut a, &mut seq);
    seq
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::HashSet;

    fn check_de_bruijn(k: usize, n: usize) {
        let seq = de_bruijn(k, n);
        let expected_len = k.pow(n as u32);
        assert_eq!(seq.len(), expected_len);
        assert!(seq.iter().all(|&x| x < k));
        let mut seen = HashSet::new();
        for start in 0..expected_len {
            let win: Vec<usize> = (0..n).map(|d| seq[(start + d) % expected_len]).collect();
            assert!(seen.insert(win));
        }
        assert_eq!(seen.len(), expected_len);
    }

    #[test]
    fn small_and_edge_cases() {
        assert_eq!(de_bruijn(0, 3), Vec::<usize>::new());
        assert_eq!(de_bruijn(3, 0), vec![0]);
        for k in 1usize..=4 {
            for n in 1usize..=4 {
                if k.pow(n as u32) <= 256 {
                    check_de_bruijn(k, n);
                }
            }
        }
    }

    #[test]
    fn random_params() {
        let mut rng = StdRng::seed_from_u64(110);
        for _ in 0..50 {
            let k = rng.gen_range(1..=5);
            let max_n = match k {
                1 => 8,
                2 => 10,
                3 => 6,
                4 => 5,
                _ => 4,
            };
            let n = rng.gen_range(1..=max_n);
            check_de_bruijn(k, n);
        }
    }
}
