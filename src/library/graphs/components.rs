/// Connected components of an undirected graph (0-indexed adjacency list, edges in both
/// directions). Components are ordered by their smallest vertex; vertices inside a
/// component are in DFS discovery order (first one is the smallest). O(V + E).
pub fn connected_components(adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = adj.len();
    let mut seen = vec![false; n];
    let mut comps = Vec::new();
    let mut stk = Vec::new();
    for s in 0..n {
        if seen[s] {
            continue;
        }
        seen[s] = true;
        stk.push(s);
        let mut comp = Vec::new();
        while let Some(u) = stk.pop() {
            comp.push(u);
            for &v in &adj[u] {
                if !seen[v] {
                    seen[v] = true;
                    stk.push(v);
                }
            }
        }
        comps.push(comp);
    }
    comps
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::dsu::DSU;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small() {
        // 0 - 2, 1 - 3 - 4, 5 isolated
        let adj = vec![vec![2], vec![3], vec![0], vec![1, 4], vec![3], vec![]];
        let mut comps = connected_components(&adj);
        comps.iter_mut().for_each(|c| c.sort());
        assert_eq!(comps, vec![vec![0, 2], vec![1, 3, 4], vec![5]]);
    }

    #[test]
    fn random_vs_dsu() {
        let mut rng = StdRng::seed_from_u64(5);
        for _ in 0..300 {
            let n = rng.gen_range(0..12);
            let m = if n == 0 { 0 } else { rng.gen_range(0..15) };
            let mut adj = vec![vec![]; n];
            let mut dsu = DSU::new(n);
            for _ in 0..m {
                let (u, v) = (rng.gen_range(0..n), rng.gen_range(0..n));
                adj[u].push(v);
                adj[v].push(u);
                dsu.merge(u, v);
            }
            let comps = connected_components(&adj);
            let mut seen = vec![false; n];
            for c in &comps {
                for &v in c {
                    assert!(!seen[v]);
                    seen[v] = true;
                    assert_eq!(dsu.find(v), dsu.find(c[0]));
                }
                assert_eq!(c.len(), dsu.size(c[0]));
            }
            assert!(seen.iter().all(|&x| x));
        }
    }
}
