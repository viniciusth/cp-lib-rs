use std::collections::VecDeque;

/// 2-colors an undirected graph (0-indexed adjacency list, edges in both directions).
/// Returns `Some(color)` with `color[v]` in {0, 1}, or `None` if not bipartite. O(V + E).
pub fn bipartite_coloring(adj: &[Vec<usize>]) -> Option<Vec<u8>> {
    let n = adj.len();
    let mut color = vec![u8::MAX; n];
    let mut q = VecDeque::new();
    for s in 0..n {
        if color[s] != u8::MAX {
            continue;
        }
        color[s] = 0;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            for &v in &adj[u] {
                if color[v] == u8::MAX {
                    color[v] = color[u] ^ 1;
                    q.push_back(v);
                } else if color[v] == color[u] {
                    return None;
                }
            }
        }
    }
    Some(color)
}

/// Splits an undirected graph into its two sides `(color 0, color 1)`,
/// or `None` if not bipartite. See [`bipartite_coloring`].
pub fn bipartite_sides(adj: &[Vec<usize>]) -> Option<(Vec<usize>, Vec<usize>)> {
    let color = bipartite_coloring(adj)?;
    Some((0..adj.len()).partition(|&v| color[v] == 0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn even_and_odd_cycles() {
        let square = vec![vec![1, 3], vec![0, 2], vec![1, 3], vec![2, 0], vec![]];
        let c = bipartite_coloring(&square).unwrap();
        for u in 0..square.len() {
            for &v in &square[u] {
                assert_ne!(c[u], c[v]);
            }
        }
        let triangle = vec![vec![1, 2], vec![0, 2], vec![0, 1]];
        assert_eq!(bipartite_coloring(&triangle), None);
    }
}
