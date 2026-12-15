/// Longest increasing subsequence indices on `a` (0-indexed).
/// `strict = true` requires `a[i] < a[j]`, `false` allows `a[i] <= a[j]`; O(n log n) time, O(n) space.
pub fn lis_indices<T: Ord>(a: &[T], strict: bool) -> Vec<usize> {
    if a.is_empty() {
        return Vec::new();
    }
    let mut tails: Vec<usize> = Vec::new();
    let mut prev = vec![usize::MAX; a.len()];
    for (i, x) in a.iter().enumerate() {
        let pos = if strict {
            tails.partition_point(|&j| a[j] < *x)
        } else {
            tails.partition_point(|&j| a[j] <= *x)
        };
        if pos > 0 {
            prev[i] = tails[pos - 1];
        }
        if pos == tails.len() {
            tails.push(i);
        } else {
            tails[pos] = i;
        }
    }
    let mut res = Vec::with_capacity(tails.len());
    let mut cur = *tails.last().unwrap();
    while cur != usize::MAX {
        res.push(cur);
        cur = prev[cur];
    }
    res.reverse();
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_lis_len(a: &[i32], strict: bool) -> usize {
        let n = a.len();
        let mut dp = vec![1usize; n];
        let mut best = 0;
        for i in 0..n {
            for j in 0..i {
                let ok = if strict { a[j] < a[i] } else { a[j] <= a[i] };
                if ok {
                    dp[i] = dp[i].max(dp[j] + 1);
                }
            }
            best = best.max(dp[i]);
        }
        best
    }

    fn verify_lis(a: &[i32], strict: bool) {
        let idx = lis_indices(a, strict);
        assert_eq!(idx.len(), brute_lis_len(a, strict));
        for w in idx.windows(2) {
            assert!(w[0] < w[1]);
            if strict {
                assert!(a[w[0]] < a[w[1]]);
            } else {
                assert!(a[w[0]] <= a[w[1]]);
            }
        }
    }

    #[test]
    fn unit_lis() {
        assert_eq!(lis_indices::<i32>(&[], true), Vec::<usize>::new());
        assert_eq!(lis_indices(&[5], true), vec![0]);
        assert_eq!(lis_indices(&[3, 3, 3], true).len(), 1);
        assert_eq!(lis_indices(&[3, 3, 3], false), vec![0, 1, 2]);
        verify_lis(&[10, 9, 2, 5, 3, 7, 101, 18], true);
        verify_lis(&[10, 9, 2, 5, 3, 7, 101, 18], false);
    }

    #[test]
    fn random_lis_vs_brute() {
        let mut rng = StdRng::seed_from_u64(101);
        for _ in 0..500 {
            let n = rng.gen_range(0..=50);
            let max_v = rng.gen_range(1..=15);
            let a: Vec<i32> = (0..n).map(|_| rng.gen_range(0..max_v)).collect();
            verify_lis(&a, true);
            verify_lis(&a, false);
        }
    }
}
