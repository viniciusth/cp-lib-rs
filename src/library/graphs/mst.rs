use crate::library::structures::dsu::DSU;
use std::{cmp::Reverse, collections::BinaryHeap};

/// Minimum spanning forest (Prim's) of an undirected graph.
/// Adjacency list of `(to, weight)`, 0-indexed, each edge present in both directions.
/// Returns `(total_weight, edges)` with edges as `(parent, child, weight)`. O(E log E).
pub fn prim(adj: &[Vec<(usize, i64)>]) -> (i64, Vec<(usize, usize, i64)>) {
    let n = adj.len();
    let mut used = vec![false; n];
    let mut total = 0;
    let mut edges = Vec::with_capacity(n.saturating_sub(1));
    let mut pq = BinaryHeap::new();
    for s in 0..n {
        if used[s] {
            continue;
        }
        pq.push(Reverse((0, s, usize::MAX)));
        while let Some(Reverse((w, u, p))) = pq.pop() {
            if used[u] {
                continue;
            }
            used[u] = true;
            if p != usize::MAX {
                total += w;
                edges.push((p, u, w));
            }
            for &(v, wv) in &adj[u] {
                if !used[v] {
                    pq.push(Reverse((wv, v, u)));
                }
            }
        }
    }
    (total, edges)
}

/// Minimum spanning forest (Kruskal's) of an undirected graph with 0-indexed edges `(u, v, weight)`.
/// Handles disconnected graphs, parallel edges, self-loops, and negative weights.
/// Returns `(total_weight, chosen_edges)` in non-decreasing weight order. O(E log E).
pub fn kruskal(n: usize, edges: &[(usize, usize, i64)]) -> (i64, Vec<(usize, usize, i64)>) {
    let mut sorted = edges.to_vec();
    sorted.sort_unstable_by_key(|&(_, _, w)| w);
    let mut dsu = DSU::new(n);
    let mut total = 0;
    let mut chosen = Vec::with_capacity(n.saturating_sub(1));
    for (u, v, w) in sorted {
        if dsu.merge(u, v) {
            total += w;
            chosen.push((u, v, w));
        }
    }
    (total, chosen)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn random_vs_kruskal() {
        let mut rng = StdRng::seed_from_u64(2);
        for _ in 0..300 {
            let n = rng.gen_range(1..10);
            let m = rng.gen_range(0..25);
            let mut adj = vec![vec![]; n];
            let mut raw = Vec::with_capacity(m);
            for _ in 0..m {
                let (u, v, w) = (
                    rng.gen_range(0..n),
                    rng.gen_range(0..n),
                    rng.gen_range(-5..10),
                );
                adj[u].push((v, w));
                adj[v].push((u, w));
                raw.push((u, v, w));
            }
            let (ktotal, kedges) = kruskal(n, &raw);
            let (ptotal, pedges) = prim(&adj);
            assert_eq!(ptotal, ktotal);
            assert_eq!(pedges.len(), kedges.len());
            assert_eq!(kedges.iter().map(|e| e.2).sum::<i64>(), ktotal);
            assert!(kedges.windows(2).all(|w| w[0].2 <= w[1].2));
        }
    }
}
