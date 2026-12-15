use std::collections::VecDeque;

/// Shortest simple cycle length in a 0-indexed simple undirected unweighted graph, or `None` if acyclic.
/// Assumes no self-loops or parallel edges. O(V(V + E)).
pub fn girth(adj: &[Vec<usize>]) -> Option<usize> {
    let n = adj.len();
    let mut ans = usize::MAX;
    let mut dist = vec![usize::MAX; n];
    let mut parent = vec![usize::MAX; n];
    let mut q = VecDeque::new();
    for s in 0..n {
        dist.fill(usize::MAX);
        parent.fill(usize::MAX);
        q.clear();
        dist[s] = 0;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            if 2 * dist[u] + 1 >= ans {
                break;
            }
            for &v in &adj[u] {
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    parent[v] = u;
                    q.push_back(v);
                } else if v != parent[u] && u != parent[v] {
                    ans = ans.min(dist[u] + dist[v] + 1);
                }
            }
        }
    }
    if ans == usize::MAX {
        None
    } else {
        Some(ans)
    }
}

/// Counts triangles (3-cycles) in a 0-indexed simple undirected graph. O(m sqrt m).
pub fn count_triangles(adj: &[Vec<usize>]) -> u64 {
    let n = adj.len();
    let ord = |u: usize| (adj[u].len(), u);
    let mut dir = vec![vec![]; n];
    for u in 0..n {
        for &v in &adj[u] {
            if ord(u) < ord(v) {
                dir[u].push(v);
            }
        }
    }
    let mut mark = vec![usize::MAX; n];
    let mut ans = 0u64;
    for u in 0..n {
        for &v in &dir[u] {
            mark[v] = u;
        }
        for &v in &dir[u] {
            for &w in &dir[v] {
                if mark[w] == u {
                    ans += 1;
                }
            }
        }
    }
    ans
}

/// Counts 4-cycles (C4 subgraphs) in a 0-indexed simple undirected graph. O(m sqrt m).
pub fn count_4_cycles(adj: &[Vec<usize>]) -> u64 {
    let n = adj.len();
    let ord = |u: usize| (adj[u].len(), u);
    let mut low_adj = vec![vec![]; n];
    for u in 0..n {
        for &v in &adj[u] {
            if ord(v) < ord(u) {
                low_adj[u].push(v);
            }
        }
    }
    let mut cnt = vec![0u64; n];
    let mut touched = Vec::new();
    let mut ans = 0u64;
    for u in 0..n {
        let ou = ord(u);
        for &v in &low_adj[u] {
            for &w in &adj[v] {
                if ord(w) < ou {
                    if cnt[w] == 0 {
                        touched.push(w);
                    }
                    ans += cnt[w];
                    cnt[w] += 1;
                }
            }
        }
        for w in touched.drain(..) {
            cnt[w] = 0;
        }
    }
    ans
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn make_simple(n: usize, edges: &[(usize, usize)]) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for &(u, v) in edges {
            if u != v && !adj[u].contains(&v) {
                adj[u].push(v);
                adj[v].push(u);
            }
        }
        adj
    }

    #[test]
    fn small_graphs() {
        let tree = make_simple(4, &[(0, 1), (1, 2), (2, 3)]);
        assert_eq!(girth(&tree), None);
        assert_eq!(count_triangles(&tree), 0);
        assert_eq!(count_4_cycles(&tree), 0);

        // K4: girth 3, 4 triangles, 3 four-cycles
        let k4 = make_simple(4, &[(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]);
        assert_eq!(girth(&k4), Some(3));
        assert_eq!(count_triangles(&k4), 4);
        assert_eq!(count_4_cycles(&k4), 3);

        // C5
        let c5 = make_simple(5, &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]);
        assert_eq!(girth(&c5), Some(5));
        assert_eq!(count_triangles(&c5), 0);
        assert_eq!(count_4_cycles(&c5), 0);
    }

    #[test]
    fn random_vs_bruteforce() {
        let mut rng = StdRng::seed_from_u64(109);
        for _ in 0..300 {
            let n = rng.gen_range(1..10);
            let mut has = vec![vec![false; n]; n];
            let mut adj = vec![vec![]; n];
            for u in 0..n {
                for v in u + 1..n {
                    if rng.gen_bool(0.45) {
                        has[u][v] = true;
                        has[v][u] = true;
                        adj[u].push(v);
                        adj[v].push(u);
                    }
                }
            }

            // Brute triangles
            let mut tri = 0u64;
            for a in 0..n {
                for b in a + 1..n {
                    if !has[a][b] {
                        continue;
                    }
                    for c in b + 1..n {
                        if has[a][c] && has[b][c] {
                            tri += 1;
                        }
                    }
                }
            }
            assert_eq!(count_triangles(&adj), tri);

            // Brute 4-cycles: count unordered pairs of opposite corners {a, c} with common neighbors {b, d} -> divide by 2
            let mut c4_twice = 0u64;
            for a in 0..n {
                for c in a + 1..n {
                    let mut common = 0u64;
                    for b in 0..n {
                        if b != a && b != c && has[a][b] && has[c][b] {
                            common += 1;
                        }
                    }
                    c4_twice += common * common.saturating_sub(1) / 2;
                }
            }
            assert_eq!(count_4_cycles(&adj), c4_twice / 2);

            // Brute girth via DFS over simple paths
            let mut best = usize::MAX;
            fn dfs_girth(
                start: usize,
                u: usize,
                len: usize,
                vis: &mut [bool],
                adj: &[Vec<usize>],
                best: &mut usize,
            ) {
                if len >= *best {
                    return;
                }
                for &v in &adj[u] {
                    if v == start && len >= 3 {
                        *best = (*best).min(len);
                    } else if !vis[v] && v > start {
                        vis[v] = true;
                        dfs_girth(start, v, len + 1, vis, adj, best);
                        vis[v] = false;
                    }
                }
            }
            let mut vis = vec![false; n];
            for s in 0..n {
                vis[s] = true;
                dfs_girth(s, s, 1, &mut vis, &adj, &mut best);
                vis[s] = false;
            }
            let expected_girth = if best == usize::MAX { None } else { Some(best) };
            assert_eq!(girth(&adj), expected_girth);
        }
    }
}
