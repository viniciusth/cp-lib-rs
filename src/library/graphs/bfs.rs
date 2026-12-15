use std::collections::VecDeque;

/// Unweighted shortest paths from `src` on a 0-indexed adjacency list.
/// `dist[v] == usize::MAX` if `v` is unreachable. O(V + E).
pub fn bfs(adj: &[Vec<usize>], src: usize) -> Vec<usize> {
    multi_source_bfs(adj, &[src])
}

/// Vertices reachable from `x`, in the order BFS visits them (`x` first). O(V + E).
pub fn bfs_walk(x: usize, adj: &[Vec<usize>]) -> Vec<usize> {
    let mut seen = vec![false; adj.len()];
    seen[x] = true;
    let mut order = vec![x];
    let mut i = 0;
    while i < order.len() {
        let u = order[i];
        i += 1;
        for &v in &adj[u] {
            if !seen[v] {
                seen[v] = true;
                order.push(v);
            }
        }
    }
    order
}

/// Unweighted distance from the nearest of `sources`.
/// `dist[v] == usize::MAX` if `v` is unreachable. O(V + E).
pub fn multi_source_bfs(adj: &[Vec<usize>], sources: &[usize]) -> Vec<usize> {
    let mut dist = vec![usize::MAX; adj.len()];
    let mut q = VecDeque::new();
    for &s in sources {
        if dist[s] == usize::MAX {
            dist[s] = 0;
            q.push_back(s);
        }
    }
    while let Some(u) = q.pop_front() {
        for &v in &adj[u] {
            if dist[v] == usize::MAX {
                dist[v] = dist[u] + 1;
                q.push_back(v);
            }
        }
    }
    dist
}

/// Shortest paths where every edge weight is 0 or 1. Adjacency list of `(to, weight)`.
/// `dist[v] == i64::MAX` if `v` is unreachable. O(V + E).
pub fn zero_one_bfs(adj: &[Vec<(usize, i64)>], src: usize) -> Vec<i64> {
    let mut dist = vec![i64::MAX; adj.len()];
    let mut q = VecDeque::new();
    dist[src] = 0;
    q.push_back(src);
    while let Some(u) = q.pop_front() {
        for &(v, w) in &adj[u] {
            debug_assert!(w == 0 || w == 1, "0-1 BFS requires weights in {{0, 1}}");
            let nd = dist[u] + w;
            if nd < dist[v] {
                dist[v] = nd;
                if w == 0 {
                    q.push_front(v);
                } else {
                    q.push_back(v);
                }
            }
        }
    }
    dist
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bfs_path_and_unreachable() {
        // 0 - 1 - 2   3
        let adj = vec![vec![1], vec![0, 2], vec![1], vec![]];
        assert_eq!(bfs(&adj, 0), vec![0, 1, 2, usize::MAX]);
        assert_eq!(multi_source_bfs(&adj, &[0, 2]), vec![0, 1, 0, usize::MAX]);
    }

    #[test]
    fn order() {
        // 0 -> {2, 1}, 1 -> 3, 2 -> 3, 4 unreachable
        let adj = vec![vec![2, 1], vec![3], vec![3], vec![0], vec![0]];
        assert_eq!(bfs_walk(0, &adj), vec![0, 2, 1, 3]);
        assert_eq!(bfs_walk(4, &adj), vec![4, 0, 2, 1, 3]);
    }

    #[test]
    fn zero_one() {
        // 0 -1-> 1, 0 -1-> 2, 2 -0-> 1, 1 -1-> 3
        let adj = vec![vec![(1, 1), (2, 1)], vec![(3, 1)], vec![(1, 0)], vec![]];
        assert_eq!(zero_one_bfs(&adj, 0), vec![0, 1, 1, 2]);
    }
}
