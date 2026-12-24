/// Computes the diameter of an unweighted 0-indexed tree via two BFS passes.
/// Returns `(len, u, v, path)` where `path[0] == u`, `path.last() == Some(&v)`,
/// and `path.len() == len + 1`. O(n).
pub fn tree_diameter_unweighted(adj: &[Vec<usize>]) -> (usize, usize, usize, Vec<usize>) {
    let n = adj.len();
    assert!(n > 0);
    let farthest = |start: usize| -> (usize, Vec<usize>, Vec<usize>) {
        let mut dist = vec![usize::MAX; n];
        let mut parent = vec![usize::MAX; n];
        let mut q = Vec::with_capacity(n);
        dist[start] = 0;
        q.push(start);
        let mut far = start;
        let mut idx = 0;
        while idx < q.len() {
            let u = q[idx];
            idx += 1;
            if dist[u] > dist[far] {
                far = u;
            }
            for &v in &adj[u] {
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    parent[v] = u;
                    q.push(v);
                }
            }
        }
        (far, dist, parent)
    };

    let (u, _, _) = farthest(0);
    let (v, dist, parent) = farthest(u);
    let mut path = Vec::with_capacity(dist[v] + 1);
    let mut cur = v;
    while cur != usize::MAX {
        path.push(cur);
        cur = parent[cur];
    }
    path.reverse();
    (dist[v], u, v, path)
}

/// Computes the diameter of a weighted 0-indexed tree with non-negative edge weights.
/// Returns `(len, u, v, path)` where `path` is the vertex sequence from `u` to `v`. O(n).
pub fn tree_diameter_weighted(adj: &[Vec<(usize, i64)>]) -> (i64, usize, usize, Vec<usize>) {
    let n = adj.len();
    assert!(n > 0);
    let farthest = |start: usize| -> (usize, Vec<i64>, Vec<usize>) {
        let mut dist = vec![-1i64; n];
        let mut parent = vec![usize::MAX; n];
        let mut stk = Vec::with_capacity(n);
        dist[start] = 0;
        stk.push(start);
        let mut far = start;
        while let Some(u) = stk.pop() {
            if dist[u] > dist[far] {
                far = u;
            }
            for &(v, w) in &adj[u] {
                debug_assert!(
                    w >= 0,
                    "tree_diameter_weighted requires non-negative weights"
                );
                if dist[v] == -1 {
                    dist[v] = dist[u] + w;
                    parent[v] = u;
                    stk.push(v);
                }
            }
        }
        (far, dist, parent)
    };

    let (u, _, _) = farthest(0);
    let (v, dist, parent) = farthest(u);
    let mut path = Vec::new();
    let mut cur = v;
    while cur != usize::MAX {
        path.push(cur);
        cur = parent[cur];
    }
    path.reverse();
    (dist[v], u, v, path)
}

/// Returns the 1 or 2 centers of an unweighted 0-indexed tree (minimizing max distance
/// to any other vertex), in ascending vertex order. O(n).
pub fn tree_centers(adj: &[Vec<usize>]) -> Vec<usize> {
    if adj.is_empty() {
        return Vec::new();
    }
    let (_, _, _, path) = tree_diameter_unweighted(adj);
    let m = path.len();
    if m % 2 == 1 {
        vec![path[m / 2]]
    } else {
        let mut c = vec![path[m / 2 - 1], path[m / 2]];
        c.sort_unstable();
        c
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn random_tree(rng: &mut StdRng, n: usize) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for v in 1..n {
            let u = rng.gen_range(0..v);
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    fn all_pairs_unweighted(adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
        let n = adj.len();
        let mut d = vec![vec![usize::MAX; n]; n];
        for s in 0..n {
            d[s][s] = 0;
            let mut q = vec![s];
            let mut i = 0;
            while i < q.len() {
                let u = q[i];
                i += 1;
                for &v in &adj[u] {
                    if d[s][v] == usize::MAX {
                        d[s][v] = d[s][u] + 1;
                        q.push(v);
                    }
                }
            }
        }
        d
    }

    #[test]
    fn single_and_two_vertices() {
        assert_eq!(tree_diameter_unweighted(&[vec![]]), (0, 0, 0, vec![0]));
        assert_eq!(tree_diameter_weighted(&[vec![]]), (0, 0, 0, vec![0]));
        assert_eq!(tree_centers(&[vec![]]), vec![0]);

        let adj2 = vec![vec![1], vec![0]];
        assert_eq!(tree_centers(&adj2), vec![0, 1]);
    }

    #[test]
    fn random_vs_brute() {
        let mut rng = StdRng::seed_from_u64(707);
        for _ in 0..200 {
            let n = rng.gen_range(1..35);
            let adj = random_tree(&mut rng, n);
            let dists = all_pairs_unweighted(&adj);

            let want_diam = dists
                .iter()
                .flat_map(|row| row.iter())
                .copied()
                .max()
                .unwrap();
            let (len, u, v, path) = tree_diameter_unweighted(&adj);
            assert_eq!(len, want_diam);
            assert_eq!(path.first(), Some(&u));
            assert_eq!(path.last(), Some(&v));
            assert_eq!(path.len(), len + 1);
            assert_eq!(dists[u][v], len);
            for w in path.windows(2) {
                assert!(adj[w[0]].contains(&w[1]));
            }

            let ecc: Vec<usize> = dists
                .iter()
                .map(|row| row.iter().copied().max().unwrap())
                .collect();
            let min_ecc = ecc.iter().copied().min().unwrap();
            let want_centers: Vec<usize> = (0..n).filter(|&x| ecc[x] == min_ecc).collect();
            assert_eq!(tree_centers(&adj), want_centers);

            // Weighted version with random non-negative weights
            let mut wadj = vec![vec![]; n];
            let mut edge_w = vec![vec![0i64; n]; n];
            for x in 0..n {
                for &y in &adj[x] {
                    if x < y {
                        let w = rng.gen_range(0..=50);
                        wadj[x].push((y, w));
                        wadj[y].push((x, w));
                        edge_w[x][y] = w;
                        edge_w[y][x] = w;
                    }
                }
            }
            let (wlen, wu, wv, wpath) = tree_diameter_weighted(&wadj);
            let mut wd = vec![vec![-1i64; n]; n];
            for s in 0..n {
                wd[s][s] = 0;
                let mut stk = vec![s];
                while let Some(x) = stk.pop() {
                    for &(y, w) in &wadj[x] {
                        if wd[s][y] == -1 {
                            wd[s][y] = wd[s][x] + w;
                            stk.push(y);
                        }
                    }
                }
            }
            let want_wdiam = wd.iter().flat_map(|r| r.iter()).copied().max().unwrap();
            assert_eq!(wlen, want_wdiam);
            assert_eq!(wpath.first(), Some(&wu));
            assert_eq!(wpath.last(), Some(&wv));
            assert_eq!(wd[wu][wv], wlen);
            let sum_path: i64 = wpath.windows(2).map(|w| edge_w[w[0]][w[1]]).sum();
            assert_eq!(sum_path, wlen);
        }
    }
}
