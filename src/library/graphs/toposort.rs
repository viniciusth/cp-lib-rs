/// Topological order of a directed graph (Kahn's algorithm), 0-indexed adjacency list.
/// Returns `None` if the graph has a cycle. O(V + E).
pub fn toposort(adj: &[Vec<usize>]) -> Option<Vec<usize>> {
    let n = adj.len();
    let mut indeg = vec![0usize; n];
    for edges in adj {
        for &v in edges {
            indeg[v] += 1;
        }
    }
    let mut order: Vec<usize> = (0..n).filter(|&v| indeg[v] == 0).collect();
    let mut i = 0;
    while i < order.len() {
        let u = order[i];
        i += 1;
        for &v in &adj[u] {
            indeg[v] -= 1;
            if indeg[v] == 0 {
                order.push(v);
            }
        }
    }
    (order.len() == n).then_some(order)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dag() {
        let adj = vec![vec![1, 2], vec![3], vec![3], vec![]];
        let order = toposort(&adj).unwrap();
        let mut pos = vec![0; 4];
        for (i, &v) in order.iter().enumerate() {
            pos[v] = i;
        }
        for u in 0..4 {
            for &v in &adj[u] {
                assert!(pos[u] < pos[v]);
            }
        }
    }

    #[test]
    fn cycle() {
        let adj = vec![vec![1], vec![2], vec![0], vec![]];
        assert_eq!(toposort(&adj), None);
        assert_eq!(toposort(&[vec![0]]), None);
    }
}
