use crate::library::graphs::dinic::Dinic;

/// Gomory-Hu tree (all-pairs minimum cuts) of a 0-indexed undirected weighted graph.
/// `edges` are `(u, v, cap)` with non-negative `cap`; returns `n - 1` tree edges `(u, v, min_cut)`.
/// For any `s != t`, the minimum edge weight on the `s-t` path in the tree equals the `s-t` min-cut.
/// Complexity: `O(V * max_flow)`.
pub fn gomory_hu_tree(n: usize, edges: &[(usize, usize, i64)]) -> Vec<(usize, usize, i64)> {
    if n <= 1 {
        return Vec::new();
    }
    let mut dinic = Dinic::new(n);
    for &(u, v, cap) in edges {
        if u != v {
            dinic.add_edge(u, v, cap);
            dinic.add_edge(v, u, cap);
        }
    }

    let mut p = vec![0usize; n];
    let mut tree = Vec::with_capacity(n - 1);
    for i in 1..n {
        dinic.reset_flow();
        let cut = dinic.max_flow(i, p[i]);
        let side = dinic.min_cut(i);
        tree.push((i, p[i], cut));
        for j in (i + 1)..n {
            if side[j] && p[j] == p[i] {
                p[j] = i;
            }
        }
    }
    tree
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn tree_path_min(n: usize, tree: &[(usize, usize, i64)], s: usize, t: usize) -> i64 {
        let mut adj = vec![vec![]; n];
        for &(u, v, w) in tree {
            adj[u].push((v, w));
            adj[v].push((u, w));
        }
        fn dfs(
            u: usize,
            p: usize,
            t: usize,
            cur_min: i64,
            adj: &[Vec<(usize, i64)>],
        ) -> Option<i64> {
            if u == t {
                return Some(cur_min);
            }
            for &(v, w) in &adj[u] {
                if v != p {
                    if let Some(res) = dfs(v, u, t, cur_min.min(w), adj) {
                        return Some(res);
                    }
                }
            }
            None
        }
        dfs(s, usize::MAX, t, i64::MAX, &adj).unwrap()
    }

    #[test]
    fn small_and_trivial() {
        assert!(gomory_hu_tree(0, &[]).is_empty());
        assert!(gomory_hu_tree(1, &[]).is_empty());

        let edges = vec![(0, 1, 10), (1, 2, 5), (2, 0, 2), (2, 3, 4)];
        let tree = gomory_hu_tree(4, &edges);
        assert_eq!(tree.len(), 3);
        assert_eq!(tree_path_min(4, &tree, 0, 1), 12);
        assert_eq!(tree_path_min(4, &tree, 0, 2), 7);
        assert_eq!(tree_path_min(4, &tree, 0, 3), 4);
    }

    #[test]
    fn random_all_pairs_vs_dinic() {
        let mut rng = StdRng::seed_from_u64(314);
        for _ in 0..150 {
            let n = rng.gen_range(2..=10);
            let m = rng.gen_range(0..25);
            let mut edges = Vec::with_capacity(m);
            let mut dinic = Dinic::new(n);
            for _ in 0..m {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                let cap = rng.gen_range(0..=15i64);
                edges.push((u, v, cap));
                if u != v {
                    dinic.add_edge(u, v, cap);
                    dinic.add_edge(v, u, cap);
                }
            }
            let tree = gomory_hu_tree(n, &edges);
            assert_eq!(tree.len(), n - 1);
            for s in 0..n {
                for t in (s + 1)..n {
                    dinic.reset_flow();
                    let expected = dinic.max_flow(s, t);
                    let got = tree_path_min(n, &tree, s, t);
                    assert_eq!(got, expected);
                }
            }
        }
    }
}
