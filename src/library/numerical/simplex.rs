/// Result of linear program `max c^T x` subject to `A x <= b, x >= 0`.
#[derive(Clone, Debug, PartialEq)]
pub enum SimplexResult {
    Optimal(f64, Vec<f64>),
    Unbounded,
    Infeasible,
}

const EPS: f64 = 1e-9;

/// Two-phase Simplex solver for `max c^T x` s.t. `A x <= b, x >= 0` using Bland's anti-cycling rule.
/// 0-indexed `a: m x n`, `b: m`, `c: n`; uses tolerance `1e-9`.
pub fn simplex(a: &[Vec<f64>], b: &[f64], c: &[f64]) -> SimplexResult {
    let m = a.len();
    let n = c.len();
    assert_eq!(b.len(), m, "b length must match number of constraints");
    for row in a {
        assert_eq!(row.len(), n, "matrix row length must match c length");
    }

    if n == 0 {
        return if b.iter().all(|&bi| bi >= -EPS) {
            SimplexResult::Optimal(0.0, Vec::new())
        } else {
            SimplexResult::Infeasible
        };
    }
    if m == 0 {
        return if c.iter().any(|&ci| ci > EPS) {
            SimplexResult::Unbounded
        } else {
            SimplexResult::Optimal(0.0, vec![0.0; n])
        };
    }

    // Tableau D: (m + 2) x (n + 2).
    // Cols 0..n are non-basic real/slack vars; col n is auxiliary var x_aux; col n+1 is RHS.
    // Row m is Phase-2 objective; row m+1 is Phase-1 objective (-x_aux).
    let mut d = vec![vec![0.0; n + 2]; m + 2];
    for i in 0..m {
        d[i][..n].copy_from_slice(&a[i]);
        d[i][n] = -1.0;
        d[i][n + 1] = b[i];
    }
    for j in 0..n {
        d[m][j] = -c[j];
    }
    d[m + 1][n] = 1.0;

    let mut basic: Vec<usize> = (n + 1..=n + m).collect();
    let mut non_basic: Vec<usize> = (0..=n).collect();

    let pivot = |d: &mut Vec<Vec<f64>>,
                 basic: &mut Vec<usize>,
                 non_basic: &mut Vec<usize>,
                 r: usize,
                 s: usize| {
        let inv = 1.0 / d[r][s];
        for i in 0..m + 2 {
            if i == r || d[i][s].abs() <= 1e-15 {
                continue;
            }
            let factor = d[i][s] * inv;
            for j in 0..n + 2 {
                if j != s {
                    d[i][j] -= factor * d[r][j];
                }
            }
        }
        for j in 0..n + 2 {
            if j != s {
                d[r][j] *= inv;
            }
        }
        for i in 0..m + 2 {
            if i != r {
                d[i][s] *= -inv;
            }
        }
        d[r][s] = inv;
        std::mem::swap(&mut basic[r], &mut non_basic[s]);
    };

    let run_phase = |d: &mut Vec<Vec<f64>>,
                     basic: &mut Vec<usize>,
                     non_basic: &mut Vec<usize>,
                     phase: usize|
     -> bool {
        let obj = if phase == 1 { m + 1 } else { m };
        loop {
            let mut s = None;
            for j in 0..=n {
                if phase == 2 && non_basic[j] == n {
                    continue;
                }
                if d[obj][j] < -EPS {
                    if s.map_or(true, |cur| non_basic[j] < non_basic[cur]) {
                        s = Some(j);
                    }
                }
            }
            let Some(s) = s else {
                return true;
            };

            let mut r = None;
            let mut best_ratio = f64::INFINITY;
            for i in 0..m {
                if d[i][s] > EPS {
                    let ratio = d[i][n + 1] / d[i][s];
                    if ratio < best_ratio - EPS
                        || ((ratio - best_ratio).abs() <= EPS
                            && r.map_or(true, |cur| basic[i] < basic[cur]))
                    {
                        best_ratio = ratio;
                        r = Some(i);
                    }
                }
            }
            let Some(r) = r else {
                return false;
            };
            pivot(d, basic, non_basic, r, s);
        }
    };

    // Phase 1 if any b[i] < 0.
    let min_b_row = (0..m)
        .min_by(|&i, &j| d[i][n + 1].total_cmp(&d[j][n + 1]))
        .unwrap();
    if d[min_b_row][n + 1] < -EPS {
        pivot(&mut d, &mut basic, &mut non_basic, min_b_row, n);
        run_phase(&mut d, &mut basic, &mut non_basic, 1);
        if d[m + 1][n + 1] < -EPS {
            return SimplexResult::Infeasible;
        }
        if let Some(aux_row) = basic.iter().position(|&v| v == n) {
            let s = (0..=n)
                .max_by(|&j1, &j2| d[aux_row][j1].abs().total_cmp(&d[aux_row][j2].abs()))
                .unwrap();
            if d[aux_row][s].abs() > EPS {
                pivot(&mut d, &mut basic, &mut non_basic, aux_row, s);
            }
        }
    }

    if !run_phase(&mut d, &mut basic, &mut non_basic, 2) {
        return SimplexResult::Unbounded;
    }

    let mut x = vec![0.0; n];
    for i in 0..m {
        if basic[i] < n {
            x[basic[i]] = d[i][n + 1].max(0.0);
        }
    }
    SimplexResult::Optimal(d[m][n + 1], x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn check_feasible(a: &[Vec<f64>], b: &[f64], x: &[f64]) {
        for &xj in x {
            assert!(xj >= -1e-7, "negative variable {xj}");
        }
        for (row, &bi) in a.iter().zip(b) {
            let lhs: f64 = row.iter().zip(x).map(|(aij, xj)| aij * xj).sum();
            assert!(lhs <= bi + 1e-6, "constraint violated: {lhs} > {bi}");
        }
    }

    #[test]
    fn canonical_cases() {
        // Optimal
        let a = vec![vec![1.0, 1.0], vec![2.0, 1.0], vec![1.0, 2.0]];
        let b = vec![4.0, 6.0, 6.0];
        let c = vec![3.0, 4.0];
        match simplex(&a, &b, &c) {
            SimplexResult::Optimal(val, x) => {
                assert!((val - 14.0).abs() < 1e-7);
                check_feasible(&a, &b, &x);
            }
            other => panic!("expected Optimal, got {other:?}"),
        }

        // Infeasible: x0 + x1 <= 2 and x0 + x1 >= 3
        let a = vec![vec![1.0, 1.0], vec![-1.0, -1.0]];
        let b = vec![2.0, -3.0];
        let c = vec![1.0, 1.0];
        assert_eq!(simplex(&a, &b, &c), SimplexResult::Infeasible);

        // Unbounded after infeasible-looking start: x0 >= 1, max x0
        let a = vec![vec![-1.0]];
        let b = vec![-1.0];
        let c = vec![1.0];
        assert_eq!(simplex(&a, &b, &c), SimplexResult::Unbounded);

        // Empty edge cases
        assert_eq!(
            simplex(&[vec![]], &[1.0], &[]),
            SimplexResult::Optimal(0.0, vec![])
        );
        assert_eq!(simplex(&[vec![]], &[-1.0], &[]), SimplexResult::Infeasible);
        assert_eq!(simplex(&[], &[], &[1.0]), SimplexResult::Unbounded);
    }

    #[test]
    fn random_strong_duality_test() {
        // For feasible bounded LP `max c^T x s.t. A x <= b, x >= 0`,
        // dual is `min b^T y s.t. A^T y >= c, y >= 0` = `-max (-b)^T y s.t. (-A^T) y <= -c, y >= 0`.
        let mut rng = StdRng::seed_from_u64(271828);
        for _ in 0..80 {
            let m = rng.gen_range(1..=6);
            let n = rng.gen_range(1..=6);
            let a: Vec<Vec<f64>> = (0..m)
                .map(|_| (0..n).map(|_| rng.gen_range(-3.0..5.0)).collect())
                .collect();
            let x_feas: Vec<f64> = (0..n).map(|_| rng.gen_range(0.0..3.0)).collect();
            // Ensure b allows x_feas (with some slack >= -1)
            let b: Vec<f64> = (0..m)
                .map(|i| {
                    let ax: f64 = a[i].iter().zip(&x_feas).map(|(aij, xj)| aij * xj).sum();
                    ax + rng.gen_range(0.1..4.0)
                })
                .collect();
            let c: Vec<f64> = (0..n).map(|_| rng.gen_range(-4.0..4.0)).collect();

            // Build dual: max (-b)^T y s.t. (-A^T) y <= -c, y >= 0
            let at: Vec<Vec<f64>> = (0..n).map(|j| (0..m).map(|i| -a[i][j]).collect()).collect();
            let neg_c: Vec<f64> = c.iter().map(|&ci| -ci).collect();
            let neg_b: Vec<f64> = b.iter().map(|&bi| -bi).collect();

            match (simplex(&a, &b, &c), simplex(&at, &neg_c, &neg_b)) {
                (SimplexResult::Optimal(pv, px), SimplexResult::Optimal(dv, dy)) => {
                    check_feasible(&a, &b, &px);
                    check_feasible(&at, &neg_c, &dy);
                    let obj: f64 = c.iter().zip(&px).map(|(ci, xi)| ci * xi).sum();
                    assert!((obj - pv).abs() < 1e-6);
                    assert!((pv - (-dv)).abs() < 1e-6, "duality gap: {pv} vs {}", -dv);
                }
                (SimplexResult::Unbounded, SimplexResult::Infeasible) => {}
                (p, d) => panic!("unexpected primal/dual pair: {p:?} vs {d:?}"),
            }
        }
    }
}
