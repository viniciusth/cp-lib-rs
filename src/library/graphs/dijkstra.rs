use std::{cmp::Reverse, collections::BinaryHeap};

/// Single-source shortest paths with non-negative weights.
/// Adjacency list of `(to, weight)`, 0-indexed.
/// Returns `(dist, parent)`: `dist[v] == i64::MAX` if unreachable,
/// `parent[v] == usize::MAX` for `src` and unreachable vertices.
/// O((V + E) log E).
pub fn dijkstra(adj: &[Vec<(usize, i64)>], src: usize) -> (Vec<i64>, Vec<usize>) {
    let n = adj.len();
    let mut dist = vec![i64::MAX; n];
    let mut parent = vec![usize::MAX; n];
    let mut pq = BinaryHeap::new();
    dist[src] = 0;
    pq.push(Reverse((0, src)));
    while let Some(Reverse((d, u))) = pq.pop() {
        if d > dist[u] {
            continue;
        }
        for &(v, w) in &adj[u] {
            let nd = d + w;
            if nd < dist[v] {
                dist[v] = nd;
                parent[v] = u;
                pq.push(Reverse((nd, v)));
            }
        }
    }
    (dist, parent)
}

/// Rebuilds the path ending at `t` from a parent array (src first, `t` last).
/// Only meaningful if `t` is reachable.
pub fn restore_path(parent: &[usize], t: usize) -> Vec<usize> {
    let mut path = vec![t];
    let mut cur = t;
    while parent[cur] != usize::MAX {
        cur = parent[cur];
        path.push(cur);
    }
    path.reverse();
    path
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small() {
        let adj = vec![
            vec![(1, 4), (2, 1)],
            vec![(3, 1)],
            vec![(1, 2), (3, 5)],
            vec![],
            vec![],
        ];
        let (dist, par) = dijkstra(&adj, 0);
        assert_eq!(dist, vec![0, 3, 1, 4, i64::MAX]);
        assert_eq!(restore_path(&par, 3), vec![0, 2, 1, 3]);
    }

    #[test]
    fn random_vs_floyd() {
        let mut rng = StdRng::seed_from_u64(1);
        for _ in 0..200 {
            let n = rng.gen_range(1..8);
            let m = rng.gen_range(0..20);
            let mut adj = vec![vec![]; n];
            let mut fw = vec![vec![i64::MAX; n]; n];
            for i in 0..n {
                fw[i][i] = 0;
            }
            for _ in 0..m {
                let (u, v, w) = (
                    rng.gen_range(0..n),
                    rng.gen_range(0..n),
                    rng.gen_range(0..10),
                );
                adj[u].push((v, w));
                fw[u][v] = fw[u][v].min(w);
            }
            for k in 0..n {
                for i in 0..n {
                    for j in 0..n {
                        if fw[i][k] != i64::MAX && fw[k][j] != i64::MAX {
                            fw[i][j] = fw[i][j].min(fw[i][k] + fw[k][j]);
                        }
                    }
                }
            }
            for s in 0..n {
                let (dist, par) = dijkstra(&adj, s);
                assert_eq!(dist, fw[s]);
                for t in 0..n {
                    if dist[t] == i64::MAX {
                        continue;
                    }
                    let path = restore_path(&par, t);
                    assert_eq!(path[0], s);
                    let len: i64 = path
                        .windows(2)
                        .map(|e| {
                            adj[e[0]]
                                .iter()
                                .filter(|x| x.0 == e[1])
                                .map(|x| x.1)
                                .min()
                                .unwrap()
                        })
                        .sum();
                    assert_eq!(len, dist[t]);
                }
            }
        }
    }
}
