/// All-pairs shortest paths (Floyd-Warshall), 0-indexed edges `(u, v, w)`.
/// Returns `(dist, next, has_neg_cycle)`: `i64::MAX` for unreachable, `i64::MIN` (with `next = usize::MAX`)
/// for pairs affected by a negative cycle. `next[u][v]` stores the first step after `u` toward `v`. O(V^3).
pub fn floyd_warshall(
    n: usize,
    edges: &[(usize, usize, i64)],
    directed: bool,
) -> (Vec<Vec<i64>>, Vec<Vec<usize>>, bool) {
    let mut dist = vec![vec![i64::MAX; n]; n];
    let mut next = vec![vec![usize::MAX; n]; n];
    for i in 0..n {
        dist[i][i] = 0;
        next[i][i] = i;
    }
    for &(u, v, w) in edges {
        if w < dist[u][v] {
            dist[u][v] = w;
            next[u][v] = v;
        }
        if !directed && w < dist[v][u] {
            dist[v][u] = w;
            next[v][u] = u;
        }
    }
    for k in 0..n {
        for i in 0..n {
            if dist[i][k] == i64::MAX {
                continue;
            }
            for j in 0..n {
                if dist[k][j] == i64::MAX {
                    continue;
                }
                let nd = dist[i][k].saturating_add(dist[k][j]);
                if nd < dist[i][j] {
                    dist[i][j] = nd;
                    next[i][j] = next[i][k];
                }
            }
        }
    }
    let mut has_neg_cycle = false;
    for k in 0..n {
        if dist[k][k] < 0 {
            has_neg_cycle = true;
            for i in 0..n {
                if dist[i][k] == i64::MAX {
                    continue;
                }
                for j in 0..n {
                    if dist[k][j] != i64::MAX {
                        dist[i][j] = i64::MIN;
                        next[i][j] = usize::MAX;
                    }
                }
            }
        }
    }
    (dist, next, has_neg_cycle)
}

/// Reconstructs a shortest path from `u` to `v` using `next` returned by [`floyd_warshall`].
/// Returns `None` if `v` is unreachable from `u` or affected by a negative cycle.
pub fn restore_path(next: &[Vec<usize>], u: usize, v: usize) -> Option<Vec<usize>> {
    if next[u][v] == usize::MAX {
        return None;
    }
    let mut path = vec![u];
    let mut cur = u;
    while cur != v {
        cur = next[cur][v];
        if cur == usize::MAX || path.len() > next.len() {
            return None;
        }
        path.push(cur);
    }
    Some(path)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small_directed_and_undirected() {
        let edges = vec![(0, 1, 3), (1, 2, -2), (0, 2, 5)];
        let (d, nxt, neg) = floyd_warshall(3, &edges, true);
        assert!(!neg);
        assert_eq!(d[0], vec![0, 3, 1]);
        assert_eq!(d[1], vec![i64::MAX, 0, -2]);
        assert_eq!(restore_path(&nxt, 0, 2), Some(vec![0, 1, 2]));
        assert_eq!(restore_path(&nxt, 2, 0), None);
        assert_eq!(restore_path(&nxt, 2, 2), Some(vec![2]));

        let (du, nxtu, negu) = floyd_warshall(3, &[(0, 1, 4), (1, 2, 5)], false);
        assert!(!negu);
        assert_eq!(du[2][0], 9);
        assert_eq!(restore_path(&nxtu, 2, 0), Some(vec![2, 1, 0]));
    }

    #[test]
    fn negative_cycle() {
        let edges = vec![(0, 1, 1), (1, 2, -2), (2, 1, 1), (2, 3, 4)];
        let (d, nxt, neg) = floyd_warshall(4, &edges, true);
        assert!(neg);
        assert_eq!(d[0][3], i64::MIN);
        assert_eq!(restore_path(&nxt, 0, 3), None);
        assert_eq!(d[3][0], i64::MAX);
    }

    #[test]
    fn random_vs_dijkstra_and_bellman() {
        let mut rng = StdRng::seed_from_u64(102);
        for _ in 0..200 {
            let n = rng.gen_range(1..9);
            let m = rng.gen_range(0..20);
            let directed = rng.gen_bool(0.6);
            let edges: Vec<_> = (0..m)
                .map(|_| {
                    let w = if directed {
                        rng.gen_range(-4..10)
                    } else {
                        rng.gen_range(0..10)
                    };
                    (rng.gen_range(0..n), rng.gen_range(0..n), w)
                })
                .collect();
            let (dist, nxt, neg) = floyd_warshall(n, &edges, directed);
            // Cross-check against n runs of Bellman-Ford
            let mut dir_edges = edges.clone();
            if !directed {
                for &(u, v, w) in &edges {
                    if u != v {
                        dir_edges.push((v, u, w));
                    }
                }
            }
            let mut any_neg = false;
            for s in 0..n {
                let mut bf = vec![i64::MAX; n];
                bf[s] = 0;
                for _ in 0..n - 1 {
                    for &(u, v, w) in &dir_edges {
                        if bf[u] != i64::MAX && bf[u] + w < bf[v] {
                            bf[v] = bf[u] + w;
                        }
                    }
                }
                let mut bf_neg = vec![false; n];
                for _ in 0..n {
                    for &(u, v, w) in &dir_edges {
                        if bf[u] != i64::MAX && (bf_neg[u] || bf[u] + w < bf[v]) {
                            bf_neg[v] = true;
                        }
                    }
                }
                for t in 0..n {
                    if bf_neg[t] {
                        any_neg = true;
                        assert_eq!(dist[s][t], i64::MIN);
                        assert_eq!(restore_path(&nxt, s, t), None);
                    } else if bf[t] == i64::MAX {
                        assert_eq!(dist[s][t], i64::MAX);
                        assert_eq!(restore_path(&nxt, s, t), None);
                    } else {
                        assert_eq!(dist[s][t], bf[t]);
                        let path = restore_path(&nxt, s, t).unwrap();
                        assert_eq!(path[0], s);
                        assert_eq!(*path.last().unwrap(), t);
                        let sum: i64 = path
                            .windows(2)
                            .map(|w| {
                                dir_edges
                                    .iter()
                                    .filter(|e| e.0 == w[0] && e.1 == w[1])
                                    .map(|e| e.2)
                                    .min()
                                    .unwrap()
                            })
                            .sum();
                        assert_eq!(sum, dist[s][t]);
                    }
                }
            }
            assert_eq!(neg, any_neg);
        }
    }
}
