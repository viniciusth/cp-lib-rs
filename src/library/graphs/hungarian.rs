/// Minimum-weight bipartite assignment (Hungarian algorithm) for `n <= m` cost matrix.
/// 0-indexed: `cost` is `n x m`, returning `(min_cost, col_for_row)`.
/// Assumes `n <= m` and all rows have equal length `m`; supports negative costs. O(n^2 m).
pub fn hungarian(cost: &[Vec<i64>]) -> (i64, Vec<usize>) {
    let n = cost.len();
    if n == 0 {
        return (0, Vec::new());
    }
    let m = cost[0].len();
    assert!(n <= m, "hungarian requires rows <= cols");
    for row in cost {
        assert_eq!(row.len(), m, "cost matrix must be rectangular");
    }

    const INF: i64 = i64::MAX / 4;
    let mut u = vec![0i64; n + 1];
    let mut v = vec![0i64; m + 1];
    let mut p = vec![0usize; m + 1];
    let mut way = vec![0usize; m + 1];

    for i in 1..=n {
        p[0] = i;
        let mut j0 = 0usize;
        let mut minv = vec![INF; m + 1];
        let mut used = vec![false; m + 1];
        loop {
            used[j0] = true;
            let i0 = p[j0];
            let mut delta = INF;
            let mut j1 = 0usize;
            for j in 1..=m {
                if !used[j] {
                    let cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
                    if cur < minv[j] {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if minv[j] < delta {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }
            for j in 0..=m {
                if used[j] {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }
            j0 = j1;
            if p[j0] == 0 {
                break;
            }
        }
        loop {
            let j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
            if j0 == 0 {
                break;
            }
        }
    }

    let mut col_for_row = vec![0usize; n];
    for j in 1..=m {
        if p[j] != 0 {
            col_for_row[p[j] - 1] = j - 1;
        }
    }
    let min_cost = (0..n).map(|i| cost[i][col_for_row[i]]).sum();
    (min_cost, col_for_row)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_force_assignment(cost: &[Vec<i64>]) -> i64 {
        let n = cost.len();
        if n == 0 {
            return 0;
        }
        let m = cost[0].len();
        let mut used = vec![false; m];
        fn dfs(row: usize, cost: &[Vec<i64>], used: &mut [bool]) -> i64 {
            if row == cost.len() {
                return 0;
            }
            let mut best = i64::MAX / 4;
            for col in 0..used.len() {
                if !used[col] {
                    used[col] = true;
                    best = best.min(cost[row][col] + dfs(row + 1, cost, used));
                    used[col] = false;
                }
            }
            best
        }
        dfs(0, cost, &mut used)
    }

    #[test]
    fn small_square_and_rect() {
        let c1 = vec![vec![1, 2, 3], vec![2, 4, 6], vec![3, 6, 9]];
        let (min_c, assign) = hungarian(&c1);
        assert_eq!(min_c, 10);
        assert_eq!(assign.len(), 3);

        let c2 = vec![vec![-5, 10, -2, 0], vec![3, -8, 4, 1]];
        let (min_c2, assign2) = hungarian(&c2);
        assert_eq!(min_c2, -13);
        assert_eq!(assign2, vec![0, 1]);
        assert_eq!(hungarian(&[]), (0, vec![]));
    }

    #[test]
    fn random_vs_brute_force() {
        let mut rng = StdRng::seed_from_u64(99);
        for _ in 0..300 {
            let n = rng.gen_range(1..=6);
            let m = rng.gen_range(n..=7);
            let cost: Vec<Vec<i64>> = (0..n)
                .map(|_| (0..m).map(|_| rng.gen_range(-20..=20)).collect())
                .collect();
            let (got, assign) = hungarian(&cost);
            let expected = brute_force_assignment(&cost);
            assert_eq!(got, expected);

            let mut used = vec![false; m];
            let mut sum = 0i64;
            for (r, &c) in assign.iter().enumerate() {
                assert!(c < m && !used[c]);
                used[c] = true;
                sum += cost[r][c];
            }
            assert_eq!(sum, got);
        }
    }
}
