/// Knuth's interval DP optimization on closed 0-indexed intervals `[l, r]` for `0 <= l <= r < n`.
/// Computes `dp[l][l] = 0` and `dp[l][r] = min_{l <= k < r} (dp[l][k] + dp[k + 1][r]) + cost(l, r)` for `l < r`
/// in `O(n^2)` time and `O(n^2)` space; entries with `l > r` are `0`.
///
/// Required cost invariants for all `a <= b <= c <= d`:
/// 1. Quadrangle inequality: `C(a, c) + C(b, d) <= C(a, d) + C(b, c)`
/// 2. Monotonicity: `C(b, c) <= C(a, d)`.
pub fn knuth_dp(n: usize, cost: impl Fn(usize, usize) -> i64) -> Vec<Vec<i64>> {
    let mut dp = vec![vec![0i64; n]; n];
    if n <= 1 {
        return dp;
    }
    let mut opt = vec![vec![0usize; n]; n];
    for i in 0..n {
        opt[i][i] = i;
    }
    for len in 1..n {
        for l in 0..n - len {
            let r = l + len;
            let lo = opt[l][r - 1];
            let hi = opt[l + 1][r].min(r - 1);
            let mut best_val = i64::MAX;
            let mut best_k = lo;
            for k in lo..=hi {
                let cand = dp[l][k] + dp[k + 1][r];
                if cand < best_val {
                    best_val = cand;
                    best_k = k;
                }
            }
            opt[l][r] = best_k;
            dp[l][r] = best_val + cost(l, r);
        }
    }
    dp
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_knuth_dp(n: usize, cost: impl Fn(usize, usize) -> i64) -> Vec<Vec<i64>> {
        let mut dp = vec![vec![0i64; n]; n];
        for len in 1..n {
            for l in 0..n - len {
                let r = l + len;
                let mut best = i64::MAX;
                for k in l..r {
                    best = best.min(dp[l][k] + dp[k + 1][r]);
                }
                dp[l][r] = best + cost(l, r);
            }
        }
        dp
    }

    #[test]
    fn unit_knuth_dp() {
        assert_eq!(knuth_dp(0, |_, _| 0), Vec::<Vec<i64>>::new());
        assert_eq!(knuth_dp(1, |_, _| 42), vec![vec![0]]);

        // Stone merging: [4, 1, 1, 4] -> optimal merges: (1+1)=2, (4+2)=6, (6+4)=10 => 18;
        // or (4+1)=5, (1+4)=5, (5+5)=10 => 20; so 18.
        let a = [4i64, 1, 1, 4];
        let mut pref = vec![0i64; a.len() + 1];
        for i in 0..a.len() {
            pref[i + 1] = pref[i] + a[i];
        }
        let dp = knuth_dp(a.len(), |l, r| pref[r + 1] - pref[l]);
        assert_eq!(dp[0][3], 18);
    }

    #[test]
    fn random_knuth_dp_vs_brute() {
        let mut rng = StdRng::seed_from_u64(303);
        for _ in 0..200 {
            let n = rng.gen_range(0..=30);
            let a: Vec<i64> = (0..n).map(|_| rng.gen_range(0..=100)).collect();
            let mut pref = vec![0i64; n + 1];
            for i in 0..n {
                pref[i + 1] = pref[i] + a[i];
            }
            let cost = |l: usize, r: usize| pref[r + 1] - pref[l];
            assert_eq!(knuth_dp(n, cost), brute_knuth_dp(n, cost));
        }
    }
}
