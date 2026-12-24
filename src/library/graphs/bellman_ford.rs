/// Single-source shortest paths with negative edge weights (Bellman-Ford), 0-indexed directed edges `(u, v, w)`.
/// Returns `(dist, parent)`: `i64::MAX` for unreachable, `i64::MIN` for vertices reachable via a negative cycle,
/// and `parent[v] == usize::MAX` for `src`, unreachable vertices, and negative-cycle-affected vertices. O(V * E).
pub fn bellman_ford(n: usize, edges: &[(usize, usize, i64)], src: usize) -> (Vec<i64>, Vec<usize>) {
    if n == 0 {
        return (vec![], vec![]);
    }
    let mut dist = vec![i128::MAX; n];
    let mut parent = vec![usize::MAX; n];
    dist[src] = 0;
    for _ in 0..n - 1 {
        let mut changed = false;
        for &(u, v, w) in edges {
            if dist[u] != i128::MAX {
                let nd = dist[u] + w as i128;
                if nd < dist[v] {
                    dist[v] = nd;
                    parent[v] = u;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut neg = vec![false; n];
    for _ in 0..n {
        let mut changed = false;
        for &(u, v, w) in edges {
            if dist[u] == i128::MAX {
                continue;
            }
            if neg[u] || dist[u] + (w as i128) < dist[v] {
                if !neg[v] {
                    neg[v] = true;
                    parent[v] = usize::MAX;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let out = (0..n)
        .map(|i| {
            if neg[i] {
                i64::MIN
            } else if dist[i] == i128::MAX {
                i64::MAX
            } else {
                dist[i] as i64
            }
        })
        .collect();
    (out, parent)
}

/// Finds any directed negative cycle in a 0-indexed weighted graph `(u, v, w)`, or `None` if none exists.
/// Returns the cycle vertices in directed edge order `(c[0] -> c[1] -> ... -> c[k-1] -> c[0])` without repeating `c[0]`. O(V * E).
pub fn find_negative_cycle(n: usize, edges: &[(usize, usize, i64)]) -> Option<Vec<usize>> {
    if n == 0 {
        return None;
    }
    let mut dist = vec![0i128; n];
    let mut parent = vec![usize::MAX; n];
    let mut x = usize::MAX;
    for _ in 0..n {
        x = usize::MAX;
        for &(u, v, w) in edges {
            let nd = dist[u] + w as i128;
            if nd < dist[v] {
                dist[v] = nd;
                parent[v] = u;
                x = v;
            }
        }
        if x == usize::MAX {
            return None;
        }
    }
    for _ in 0..n {
        x = parent[x];
    }
    let mut cycle = Vec::new();
    let mut cur = x;
    loop {
        cycle.push(cur);
        cur = parent[cur];
        if cur == x {
            break;
        }
    }
    cycle.reverse();
    Some(cycle)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn basic_and_negative_cycle() {
        let edges = vec![(0, 1, 5), (1, 2, -3), (2, 1, 1), (0, 3, 2)];
        let (dist, par) = bellman_ford(4, &edges, 0);
        assert_eq!(dist, vec![0, i64::MIN, i64::MIN, 2]);
        assert_eq!(par[3], 0);
        let cyc = find_negative_cycle(4, &edges).unwrap();
        assert!(cyc == vec![1, 2] || cyc == vec![2, 1]);

        let dag = vec![(0, 1, -2), (1, 2, 3), (0, 2, 4)];
        let (d2, p2) = bellman_ford(3, &dag, 0);
        assert_eq!(d2, vec![0, -2, 1]);
        assert_eq!(p2, vec![usize::MAX, 0, 1]);
        assert_eq!(find_negative_cycle(3, &dag), None);
    }

    #[test]
    fn single_vertex_self_loop() {
        let edges = vec![(0, 0, -1)];
        let (dist, par) = bellman_ford(1, &edges, 0);
        assert_eq!(dist, vec![i64::MIN]);
        assert_eq!(par, vec![usize::MAX]);
        assert_eq!(find_negative_cycle(1, &edges), Some(vec![0]));
    }

    #[test]
    fn random_vs_floyd() {
        let mut rng = StdRng::seed_from_u64(101);
        for _ in 0..300 {
            let n = rng.gen_range(1..9);
            let m = rng.gen_range(0..20);
            let mut edges = Vec::with_capacity(m);
            let mut fw = vec![vec![i128::MAX; n]; n];
            for i in 0..n {
                fw[i][i] = 0;
            }
            for _ in 0..m {
                let (u, v, w) = (
                    rng.gen_range(0..n),
                    rng.gen_range(0..n),
                    rng.gen_range(-6..10),
                );
                edges.push((u, v, w));
                fw[u][v] = fw[u][v].min(w as i128);
            }
            for k in 0..n {
                for i in 0..n {
                    if fw[i][k] == i128::MAX {
                        continue;
                    }
                    for j in 0..n {
                        if fw[k][j] == i128::MAX {
                            continue;
                        }
                        fw[i][j] = fw[i][j].min(fw[i][k] + fw[k][j]);
                    }
                }
            }
            let any_neg = (0..n).any(|i| fw[i][i] < 0);
            let cyc = find_negative_cycle(n, &edges);
            assert_eq!(cyc.is_some(), any_neg);
            if let Some(c) = cyc {
                assert!(!c.is_empty());
                let mut sum = 0i64;
                for win in 0..c.len() {
                    let u = c[win];
                    let v = c[(win + 1) % c.len()];
                    let min_w = edges
                        .iter()
                        .filter(|e| e.0 == u && e.1 == v)
                        .map(|e| e.2)
                        .min()
                        .unwrap();
                    sum += min_w;
                }
                assert!(sum < 0);
            }

            let src = rng.gen_range(0..n);
            let (dist, par) = bellman_ford(n, &edges, src);
            for v in 0..n {
                let via_neg = (0..n)
                    .any(|k| fw[k][k] < 0 && fw[src][k] != i128::MAX && fw[k][v] != i128::MAX);
                if via_neg {
                    assert_eq!(dist[v], i64::MIN);
                    assert_eq!(par[v], usize::MAX);
                } else if fw[src][v] == i128::MAX {
                    assert_eq!(dist[v], i64::MAX);
                    assert_eq!(par[v], usize::MAX);
                } else {
                    assert_eq!(dist[v], fw[src][v] as i64);
                    if v != src {
                        let mut cur = v;
                        let mut len = 0i64;
                        let mut steps = 0;
                        while cur != src {
                            let p = par[cur];
                            assert_ne!(p, usize::MAX);
                            let min_w = edges
                                .iter()
                                .filter(|e| e.0 == p && e.1 == cur)
                                .map(|e| e.2)
                                .min()
                                .unwrap();
                            len += min_w;
                            cur = p;
                            steps += 1;
                            assert!(steps <= n);
                        }
                        assert_eq!(len, dist[v]);
                    }
                }
            }
        }
    }
}
