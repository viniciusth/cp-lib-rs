/// Largest rectangle in a histogram `h`: returns `(max_area, l, r)` for half-open `[l, r)`.
/// Assumes `h[i] >= 0` (returns `(0, 0, 0)` if empty or all zero); `O(n)` time, `O(n)` space.
pub fn largest_rectangle_histogram(h: &[i64]) -> (i64, usize, usize) {
    let n = h.len();
    let mut stack: Vec<usize> = Vec::with_capacity(n);
    let mut best = (0i64, 0usize, 0usize);
    for i in 0..=n {
        while let Some(&top) = stack.last() {
            if i < n && h[top] <= h[i] {
                break;
            }
            stack.pop();
            let l = stack.last().map_or(0, |&p| p + 1);
            let area = h[top] * (i - l) as i64;
            if area > best.0 {
                best = (area, l, i);
            }
        }
        if i < n {
            stack.push(i);
        }
    }
    best
}

/// Maximum non-empty contiguous subarray sum (Kadane's 1D algorithm): returns `(max_sum, l, r)` for `[l, r)`.
/// Panics if `a` is empty; handles all-negative slices; `O(n)` time, `O(1)` space.
pub fn kadane_1d(a: &[i64]) -> (i64, usize, usize) {
    assert!(!a.is_empty(), "kadane_1d requires a non-empty slice");
    let mut best_sum = a[0];
    let mut best_l = 0usize;
    let mut best_r = 1usize;
    let mut cur_sum = a[0];
    let mut cur_l = 0usize;
    for (i, &x) in a.iter().enumerate().skip(1) {
        if cur_sum < 0 {
            cur_sum = x;
            cur_l = i;
        } else {
            cur_sum += x;
        }
        if cur_sum > best_sum {
            best_sum = cur_sum;
            best_l = cur_l;
            best_r = i + 1;
        }
    }
    (best_sum, best_l, best_r)
}

/// Maximum non-empty subrectangle sum (2D Kadane): returns `(max_sum, r1, r2, c1, c2)` for `[r1, r2) x [c1, c2)`.
/// Panics if `grid` is empty, has empty rows, or ragged row lengths; `O(R^2 * C)` time, `O(C)` space.
pub fn kadane_2d(grid: &[Vec<i64>]) -> (i64, usize, usize, usize, usize) {
    assert!(
        !grid.is_empty() && !grid[0].is_empty(),
        "kadane_2d requires a non-empty grid"
    );
    let rows = grid.len();
    let cols = grid[0].len();
    let mut best: Option<(i64, usize, usize, usize, usize)> = None;
    let mut col_sum = vec![0i64; cols];
    for r1 in 0..rows {
        col_sum.fill(0);
        for r2 in r1 + 1..=rows {
            assert_eq!(
                grid[r2 - 1].len(),
                cols,
                "kadane_2d requires rectangular grid"
            );
            for c in 0..cols {
                col_sum[c] += grid[r2 - 1][c];
            }
            let (sum, c1, c2) = kadane_1d(&col_sum);
            if best.map_or(true, |(b, _, _, _, _)| sum > b) {
                best = Some((sum, r1, r2, c1, c2));
            }
        }
    }
    best.unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_array_ops() {
        assert_eq!(largest_rectangle_histogram(&[]), (0, 0, 0));
        assert_eq!(largest_rectangle_histogram(&[0, 0, 0]), (0, 0, 0));
        let (area, l, r) = largest_rectangle_histogram(&[2, 1, 5, 6, 2, 3]);
        assert_eq!((area, l, r), (10, 2, 4));

        assert_eq!(kadane_1d(&[-5, -2, -8]), (-2, 1, 2));
        assert_eq!(kadane_1d(&[-2, 1, -3, 4, -1, 2, 1, -5, 4]), (6, 3, 7));

        let g = vec![vec![-5, -2, -3], vec![-4, -1, -6]];
        assert_eq!(kadane_2d(&g), (-1, 1, 2, 1, 2));
    }

    #[test]
    fn random_histogram_vs_brute() {
        let mut rng = StdRng::seed_from_u64(707);
        for _ in 0..300 {
            let n = rng.gen_range(0..=50);
            let h: Vec<i64> = (0..n).map(|_| rng.gen_range(0..=30)).collect();
            let mut brute = 0i64;
            for l in 0..n {
                let mut mn = h[l];
                for r in l + 1..=n {
                    mn = mn.min(h[r - 1]);
                    brute = brute.max(mn * (r - l) as i64);
                }
            }
            let (area, l, r) = largest_rectangle_histogram(&h);
            assert_eq!(area, brute);
            if area > 0 {
                assert!(l < r && r <= n);
                let mn = *h[l..r].iter().min().unwrap();
                assert_eq!(mn * (r - l) as i64, area);
            }
        }
    }

    #[test]
    fn random_kadane_1d_and_2d_vs_brute() {
        let mut rng = StdRng::seed_from_u64(808);
        for _ in 0..300 {
            let n = rng.gen_range(1..=40);
            let a: Vec<i64> = (0..n).map(|_| rng.gen_range(-25..=25)).collect();
            let mut brute = i64::MIN;
            for l in 0..n {
                let mut s = 0;
                for r in l + 1..=n {
                    s += a[r - 1];
                    brute = brute.max(s);
                }
            }
            let (best, l, r) = kadane_1d(&a);
            assert_eq!(best, brute);
            assert!(l < r && r <= n);
            assert_eq!(a[l..r].iter().sum::<i64>(), best);
        }

        for _ in 0..100 {
            let rows = rng.gen_range(1..=10);
            let cols = rng.gen_range(1..=10);
            let grid: Vec<Vec<i64>> = (0..rows)
                .map(|_| (0..cols).map(|_| rng.gen_range(-20..=20)).collect())
                .collect();
            let mut brute = i64::MIN;
            for r1 in 0..rows {
                for r2 in r1 + 1..=rows {
                    for c1 in 0..cols {
                        for c2 in c1 + 1..=cols {
                            let s: i64 =
                                (r1..r2).map(|r| grid[r][c1..c2].iter().sum::<i64>()).sum();
                            brute = brute.max(s);
                        }
                    }
                }
            }
            let (best, r1, r2, c1, c2) = kadane_2d(&grid);
            assert_eq!(best, brute);
            assert!(r1 < r2 && r2 <= rows && c1 < c2 && c2 <= cols);
            let check_sum: i64 = (r1..r2).map(|r| grid[r][c1..c2].iter().sum::<i64>()).sum();
            assert_eq!(check_sum, best);
        }
    }
}
