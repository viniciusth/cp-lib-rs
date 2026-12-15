const INF: i64 = i64::MAX / 4;

/// Divide-and-conquer DP optimization returning `dp[layers]` of length `n + 1` (0-indexed prefix lengths `0..=n`).
/// Recurrence: `dp[0][0] = 0`, `dp[0][i] = INF` (`i > 0`), `dp[1][i] = cost(0, i)` (`1 <= i <= n`),
/// and `dp[k][i] = min_{0 <= j < i} (dp[k - 1][j] + cost(j, i))` for `k >= 2` (half-open segments `[j, i)`).
/// Unreachable states (`i < layers`) are `INF = i64::MAX / 4`; `O(layers * n log n)` time, `O(n)` space.
///
/// Required invariant: `opt[i] <= opt[i + 1]` for all `i`, where `opt[i]` is the minimizing split point `j` for `dp[k][i]`
/// (typically guaranteed when `cost` satisfies the quadrangle inequality `C(a, c) + C(b, d) <= C(a, d) + C(b, c)` for `a <= b <= c <= d`).
pub fn dc_dp(layers: usize, n: usize, cost: impl Fn(usize, usize) -> i64) -> Vec<i64> {
    let mut prev = vec![INF; n + 1];
    prev[0] = 0;
    if layers == 0 {
        return prev;
    }

    let mut cur = vec![INF; n + 1];
    for i in 1..=n {
        cur[i] = cost(0, i);
    }
    if layers == 1 {
        return cur;
    }

    fn solve(
        l: usize,
        r: usize,
        opt_l: usize,
        opt_r: usize,
        prev: &[i64],
        cur: &mut [i64],
        cost: &impl Fn(usize, usize) -> i64,
    ) {
        if l > r {
            return;
        }
        let mid = l + (r - l) / 2;
        let hi = opt_r.min(mid - 1);
        let mut best_val = INF;
        let mut best_j = opt_l;
        for j in opt_l..=hi {
            if prev[j] >= INF {
                continue;
            }
            let cand = prev[j] + cost(j, mid);
            if cand < best_val {
                best_val = cand;
                best_j = j;
            }
        }
        cur[mid] = best_val;
        if l < mid {
            solve(l, mid - 1, opt_l, best_j, prev, cur, cost);
        }
        if mid < r {
            solve(mid + 1, r, best_j, opt_r, prev, cur, cost);
        }
    }

    for k in 2..=layers {
        std::mem::swap(&mut prev, &mut cur);
        cur.fill(INF);
        if k > n {
            return cur;
        }
        solve(k, n, k - 1, n - 1, &prev, &mut cur, &cost);
    }
    cur
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_dc_dp(layers: usize, n: usize, cost: impl Fn(usize, usize) -> i64) -> Vec<i64> {
        let mut dp = vec![INF; n + 1];
        dp[0] = 0;
        for _ in 0..layers {
            let mut next = vec![INF; n + 1];
            for i in 1..=n {
                for j in 0..i {
                    if dp[j] < INF {
                        next[i] = next[i].min(dp[j] + cost(j, i));
                    }
                }
            }
            dp = next;
        }
        dp
    }

    #[test]
    fn unit_dc_dp() {
        // Partitioning [1, 2, 3, 4] minimizing sum of squared segment sums (satisfies quadrangle inequality).
        let a = [1i64, 2, 3, 4];
        let mut pref = vec![0i64; a.len() + 1];
        for i in 0..a.len() {
            pref[i + 1] = pref[i] + a[i];
        }
        let cost = |l: usize, r: usize| {
            let s = pref[r] - pref[l];
            s * s
        };
        assert_eq!(dc_dp(0, 4, cost), vec![0, INF, INF, INF, INF]);
        assert_eq!(dc_dp(1, 4, cost), vec![INF, 1, 9, 36, 100]);
        assert_eq!(dc_dp(2, 4, cost)[4], 36 + 16); // [1,2,3] + [4] => 6^2 + 4^2 = 52
        assert_eq!(dc_dp(5, 4, cost), vec![INF; 5]);
    }

    #[test]
    fn random_dc_dp_vs_brute() {
        let mut rng = StdRng::seed_from_u64(202);
        for _ in 0..200 {
            let n = rng.gen_range(0..=30);
            let layers = rng.gen_range(0..=n + 2);
            let a: Vec<i64> = (0..n).map(|_| rng.gen_range(0..=20)).collect();
            let mut pref = vec![0i64; n + 1];
            for i in 0..n {
                pref[i + 1] = pref[i] + a[i];
            }
            // Convex quadratic cost of subarray sum satisfies quadrangle inequality.
            let cost = |l: usize, r: usize| {
                let s = pref[r] - pref[l];
                s * s
            };
            assert_eq!(dc_dp(layers, n, cost), brute_dc_dp(layers, n, cost));
        }
    }
}
