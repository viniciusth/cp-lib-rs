/// Strongly connected components (iterative Tarjan), 0-indexed directed adjacency list.
/// Returns `(k, comp)` where `comp[v]` is in `0..k` and components are numbered in
/// topological order of the condensation: every edge `u -> v` has `comp[u] <= comp[v]`.
/// O(V + E).
pub fn scc(adj: &[Vec<usize>]) -> (usize, Vec<usize>) {
    const NONE: usize = usize::MAX;
    let n = adj.len();
    let mut tin = vec![NONE; n];
    let mut low = vec![0; n];
    let mut comp = vec![NONE; n];
    let mut stk = Vec::new();
    // (vertex, next edge index)
    let mut call: Vec<(usize, usize)> = Vec::new();
    let (mut timer, mut k) = (0, 0);
    for s in 0..n {
        if tin[s] != NONE {
            continue;
        }
        tin[s] = timer;
        low[s] = timer;
        timer += 1;
        stk.push(s);
        call.push((s, 0));
        while let Some((u, i)) = call.pop() {
            if i < adj[u].len() {
                call.push((u, i + 1));
                let v = adj[u][i];
                if tin[v] == NONE {
                    tin[v] = timer;
                    low[v] = timer;
                    timer += 1;
                    stk.push(v);
                    call.push((v, 0));
                } else if comp[v] == NONE {
                    low[u] = low[u].min(tin[v]);
                }
                continue;
            }
            if low[u] == tin[u] {
                loop {
                    let w = stk.pop().unwrap();
                    comp[w] = k;
                    if w == u {
                        break;
                    }
                }
                k += 1;
            }
            if let Some(&(p, _)) = call.last() {
                low[p] = low[p].min(low[u]);
            }
        }
    }
    // Tarjan finds components in reverse topological order.
    for c in comp.iter_mut() {
        *c = k - 1 - *c;
    }
    (k, comp)
}

/// Builds the condensation DAG (deduplicated edges, no self-loops) from the output of [`scc`].
pub fn condensation(adj: &[Vec<usize>], k: usize, comp: &[usize]) -> Vec<Vec<usize>> {
    let mut g = vec![vec![]; k];
    for u in 0..adj.len() {
        for &v in &adj[u] {
            if comp[u] != comp[v] {
                g[comp[u]].push(comp[v]);
            }
        }
    }
    for e in g.iter_mut() {
        e.sort_unstable();
        e.dedup();
    }
    g
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small() {
        // {0,1,2} -> {3} -> {4,5}
        let adj = vec![vec![1], vec![2], vec![0, 3], vec![4], vec![5], vec![4]];
        let (k, comp) = scc(&adj);
        assert_eq!(k, 3);
        assert_eq!(comp, vec![0, 0, 0, 1, 2, 2]);
        assert_eq!(condensation(&adj, k, &comp), vec![vec![1], vec![2], vec![]]);
    }

    #[test]
    fn random_vs_reachability() {
        let mut rng = StdRng::seed_from_u64(3);
        for _ in 0..300 {
            let n = rng.gen_range(1..10);
            let m = rng.gen_range(0..25);
            let mut adj = vec![vec![]; n];
            let mut reach = vec![vec![false; n]; n];
            for i in 0..n {
                reach[i][i] = true;
            }
            for _ in 0..m {
                let (u, v) = (rng.gen_range(0..n), rng.gen_range(0..n));
                adj[u].push(v);
                reach[u][v] = true;
            }
            for w in 0..n {
                for i in 0..n {
                    for j in 0..n {
                        reach[i][j] |= reach[i][w] && reach[w][j];
                    }
                }
            }
            let (k, comp) = scc(&adj);
            assert!(comp.iter().all(|&c| c < k));
            for u in 0..n {
                for v in 0..n {
                    assert_eq!(comp[u] == comp[v], reach[u][v] && reach[v][u]);
                }
                for &v in &adj[u] {
                    assert!(comp[u] <= comp[v]);
                }
            }
        }
    }
}
