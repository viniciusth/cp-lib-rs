/// Global minimum cut on an undirected weighted graph (Stoer-Wagner).
/// `w` must be a symmetric `n x n` matrix (`n >= 2`) with non-negative edge weights (`w[i][i]` ignored).
/// Returns `(cut_weight, one_side_vertices)` with `1 <= one_side_vertices.len() < n`. O(V^3).
pub fn stoer_wagner(mut w: Vec<Vec<i64>>) -> (i64, Vec<usize>) {
    let n = w.len();
    assert!(n >= 2, "stoer_wagner requires at least 2 vertices");
    let mut alive = vec![true; n];
    let mut groups: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    let mut best_cut = i64::MAX;
    let mut best_side = Vec::new();

    for phase in 0..n - 1 {
        let rem = n - phase;
        let mut in_a = vec![false; n];
        let mut key = vec![0i64; n];
        let mut prev = 0usize;
        let mut last = 0usize;

        for step in 0..rem {
            let mut sel = usize::MAX;
            for u in 0..n {
                if alive[u] && !in_a[u] && (sel == usize::MAX || key[u] > key[sel]) {
                    sel = u;
                }
            }
            in_a[sel] = true;
            prev = last;
            last = sel;
            if step + 1 == rem {
                if key[sel] < best_cut {
                    best_cut = key[sel];
                    best_side = groups[sel].clone();
                }
            } else {
                for u in 0..n {
                    if alive[u] && !in_a[u] {
                        key[u] += w[sel][u];
                    }
                }
            }
        }

        alive[last] = false;
        let moved = std::mem::take(&mut groups[last]);
        groups[prev].extend(moved);
        for u in 0..n {
            if alive[u] && u != prev {
                w[prev][u] += w[last][u];
                w[u][prev] = w[prev][u];
            }
        }
    }

    (best_cut, best_side)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_min_cut(w: &[Vec<i64>]) -> i64 {
        let n = w.len();
        let mut best = i64::MAX;
        for mask in 1usize..(1usize << (n - 1)) {
            let mut cut = 0i64;
            for i in 0..n {
                for j in (i + 1)..n {
                    if ((mask >> i) & 1) != ((mask >> j) & 1) {
                        cut += w[i][j];
                    }
                }
            }
            best = best.min(cut);
        }
        best
    }

    #[test]
    fn small_and_disconnected() {
        let w = vec![
            vec![0, 3, 1, 0],
            vec![3, 0, 2, 0],
            vec![1, 2, 0, 1],
            vec![0, 0, 1, 0],
        ];
        let (cut, side) = stoer_wagner(w);
        assert_eq!(cut, 1);
        assert!(side == vec![3] || side == vec![0, 1, 2]);

        let disc = vec![
            vec![0, 5, 0, 0],
            vec![5, 0, 0, 0],
            vec![0, 0, 0, 4],
            vec![0, 0, 4, 0],
        ];
        let (cut2, side2) = stoer_wagner(disc);
        assert_eq!(cut2, 0);
        assert_eq!(side2.len(), 2);
    }

    #[test]
    fn random_vs_brute_force() {
        let mut rng = StdRng::seed_from_u64(2025);
        for _ in 0..250 {
            let n = rng.gen_range(2..=9);
            let mut w = vec![vec![0i64; n]; n];
            for i in 0..n {
                for j in (i + 1)..n {
                    let wt = if rng.gen_bool(0.55) {
                        rng.gen_range(0..=15)
                    } else {
                        0
                    };
                    w[i][j] = wt;
                    w[j][i] = wt;
                }
            }
            let (got, side) = stoer_wagner(w.clone());
            let expected = brute_min_cut(&w);
            assert_eq!(got, expected);
            assert!(!side.is_empty() && side.len() < n);

            let mut in_side = vec![false; n];
            for &v in &side {
                assert!(!in_side[v]);
                in_side[v] = true;
            }
            let mut actual = 0i64;
            for i in 0..n {
                for j in (i + 1)..n {
                    if in_side[i] != in_side[j] {
                        actual += w[i][j];
                    }
                }
            }
            assert_eq!(actual, got);
        }
    }
}
