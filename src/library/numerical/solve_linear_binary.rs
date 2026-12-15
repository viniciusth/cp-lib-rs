use crate::library::structures::bitset::BitSet;

/// GF(2) Gaussian elimination over `n_vars` variables (0-indexed).
/// Returns `Some((particular_solution, nullspace_basis))`, or `None` if inconsistent.
/// Complexity: O(m * n_vars * ceil(n_vars / 64)).
pub fn solve_linear_binary(
    rows: &[(BitSet, bool)],
    n_vars: usize,
) -> Option<(BitSet, Vec<BitSet>)> {
    let mut mat: Vec<(BitSet, bool)> = rows
        .iter()
        .map(|(bs, rhs)| {
            assert_eq!(bs.len(), n_vars, "row BitSet length must match n_vars");
            (bs.clone(), *rhs)
        })
        .collect();

    let m = mat.len();
    let mut pivots = Vec::new();
    let mut r = 0;

    for col in 0..n_vars {
        if r >= m {
            break;
        }
        let Some(piv) = (r..m).find(|&i| mat[i].0.get(col)) else {
            continue;
        };
        mat.swap(r, piv);

        let (before_r, rest) = mat.split_at_mut(r);
        let (row_r, after_r) = rest.split_at_mut(1);
        let (piv_bs, piv_rhs) = &row_r[0];
        for (row_bs, row_rhs) in before_r.iter_mut().chain(after_r.iter_mut()) {
            if row_bs.get(col) {
                row_bs.xor_assign(piv_bs);
                *row_rhs ^= *piv_rhs;
            }
        }
        pivots.push(col);
        r += 1;
    }

    for (_, rhs) in &mat[r..] {
        if *rhs {
            return None;
        }
    }

    let mut particular = BitSet::new(n_vars);
    let mut is_pivot = vec![false; n_vars];
    for (row_idx, &pcol) in pivots.iter().enumerate() {
        if mat[row_idx].1 {
            particular.set(pcol);
        }
        is_pivot[pcol] = true;
    }

    let mut basis = Vec::new();
    for f in 0..n_vars {
        if is_pivot[f] {
            continue;
        }
        let mut v = BitSet::new(n_vars);
        v.set(f);
        for (row_idx, &pcol) in pivots.iter().enumerate() {
            if mat[row_idx].0.get(f) {
                v.set(pcol);
            }
        }
        basis.push(v);
    }

    Some((particular, basis))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn eval_system(rows: &[(BitSet, bool)], x: &BitSet) -> bool {
        rows.iter().all(|(bs, rhs)| {
            let mut parity = false;
            for j in 0..bs.len() {
                if bs.get(j) && x.get(j) {
                    parity ^= true;
                }
            }
            parity == *rhs
        })
    }

    #[test]
    fn edge_cases() {
        assert_eq!(solve_linear_binary(&[], 0), Some((BitSet::new(0), vec![])));
        assert_eq!(solve_linear_binary(&[(BitSet::new(0), true)], 0), None);
    }

    #[test]
    fn random_vs_bruteforce() {
        let mut rng = StdRng::seed_from_u64(31415);
        for _ in 0..200 {
            let n_vars = rng.gen_range(1..=10);
            let n_rows = rng.gen_range(0..=14);
            let mut rows = Vec::with_capacity(n_rows);
            for _ in 0..n_rows {
                let mut bs = BitSet::new(n_vars);
                for j in 0..n_vars {
                    if rng.gen_bool(0.5) {
                        bs.set(j);
                    }
                }
                rows.push((bs, rng.gen_bool(0.5)));
            }

            let mut brute_solutions = Vec::new();
            for mask in 0..(1usize << n_vars) {
                let mut x = BitSet::new(n_vars);
                for j in 0..n_vars {
                    if (mask >> j) & 1 != 0 {
                        x.set(j);
                    }
                }
                if eval_system(&rows, &x) {
                    brute_solutions.push(mask);
                }
            }

            let res = solve_linear_binary(&rows, n_vars);
            if brute_solutions.is_empty() {
                assert!(res.is_none());
            } else {
                let (part, basis) = res.unwrap();
                assert_eq!(1usize << basis.len(), brute_solutions.len());
                assert!(eval_system(&rows, &part));

                let mut generated = Vec::new();
                for sub in 0..(1usize << basis.len()) {
                    let mut x = part.clone();
                    for (k, b) in basis.iter().enumerate() {
                        if (sub >> k) & 1 != 0 {
                            x.xor_assign(b);
                        }
                    }
                    assert!(eval_system(&rows, &x));
                    let mut m = 0usize;
                    for j in 0..n_vars {
                        if x.get(j) {
                            m |= 1 << j;
                        }
                    }
                    generated.push(m);
                }
                generated.sort_unstable();
                assert_eq!(generated, brute_solutions);
            }
        }
    }

    #[test]
    fn large_multiword_consistency() {
        let mut rng = StdRng::seed_from_u64(999);
        let n_vars = 150;
        let n_rows = 120;
        let mut planted = BitSet::new(n_vars);
        for j in 0..n_vars {
            if rng.gen_bool(0.5) {
                planted.set(j);
            }
        }
        let mut rows = Vec::with_capacity(n_rows);
        for _ in 0..n_rows {
            let mut bs = BitSet::new(n_vars);
            let mut rhs = false;
            for j in 0..n_vars {
                if rng.gen_bool(0.5) {
                    bs.set(j);
                    rhs ^= planted.get(j);
                }
            }
            rows.push((bs, rhs));
        }
        let (part, basis) = solve_linear_binary(&rows, n_vars).unwrap();
        assert!(eval_system(&rows, &part));
        let homo: Vec<(BitSet, bool)> = rows.iter().map(|(b, _)| (b.clone(), false)).collect();
        for v in &basis {
            assert!(eval_system(&homo, v));
        }
    }
}
