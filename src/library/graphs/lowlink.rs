/// Bridges and articulation points of an undirected graph (iterative low-link).
/// 0-indexed adjacency list with each edge present in both directions; parallel edges
/// and self-loops are handled (a doubled edge is never a bridge).
/// Returns `(bridges, cut_vertices)`, bridges as `(parent, child)` in the DFS tree. O(V + E).
pub fn lowlink(adj: &[Vec<usize>]) -> (Vec<(usize, usize)>, Vec<usize>) {
    const NONE: usize = usize::MAX;
    let n = adj.len();
    let mut tin = vec![NONE; n];
    let mut low = vec![0; n];
    let mut is_cut = vec![false; n];
    let mut bridges = Vec::new();
    // (vertex, parent, next edge index, already skipped one edge to parent)
    let mut call: Vec<(usize, usize, usize, bool)> = Vec::new();
    let mut timer = 0;
    for s in 0..n {
        if tin[s] != NONE {
            continue;
        }
        tin[s] = timer;
        low[s] = timer;
        timer += 1;
        let mut root_children = 0;
        call.push((s, NONE, 0, false));
        while let Some((u, p, i, skipped)) = call.pop() {
            if i < adj[u].len() {
                let v = adj[u][i];
                if v == p && !skipped {
                    call.push((u, p, i + 1, true));
                    continue;
                }
                call.push((u, p, i + 1, skipped));
                if tin[v] == NONE {
                    tin[v] = timer;
                    low[v] = timer;
                    timer += 1;
                    if u == s {
                        root_children += 1;
                    }
                    call.push((v, u, 0, false));
                } else {
                    low[u] = low[u].min(tin[v]);
                }
                continue;
            }
            if p != NONE {
                low[p] = low[p].min(low[u]);
                if low[u] > tin[p] {
                    bridges.push((p, u));
                }
                if low[u] >= tin[p] && p != s {
                    is_cut[p] = true;
                }
            }
        }
        if root_children > 1 {
            is_cut[s] = true;
        }
    }
    let cut_vertices = (0..n).filter(|&v| is_cut[v]).collect();
    (bridges, cut_vertices)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn components(
        n: usize,
        edges: &[(usize, usize)],
        skip_edge: usize,
        skip_vertex: usize,
    ) -> usize {
        let mut p: Vec<usize> = (0..n).collect();
        fn find(p: &mut Vec<usize>, x: usize) -> usize {
            if p[x] != x {
                let r = find(p, p[x]);
                p[x] = r;
            }
            p[x]
        }
        let mut cnt = n - (skip_vertex < n) as usize;
        for (i, &(u, v)) in edges.iter().enumerate() {
            if i == skip_edge || u == skip_vertex || v == skip_vertex {
                continue;
            }
            let (a, b) = (find(&mut p, u), find(&mut p, v));
            if a != b {
                p[a] = b;
                cnt -= 1;
            }
        }
        cnt
    }

    #[test]
    fn small() {
        // triangle 0-1-2, bridge 2-3, double edge 3-4
        let adj = vec![
            vec![1, 2],
            vec![0, 2],
            vec![1, 0, 3],
            vec![2, 4, 4],
            vec![3, 3],
        ];
        let (mut bridges, cuts) = lowlink(&adj);
        bridges
            .iter_mut()
            .for_each(|e| *e = (e.0.min(e.1), e.0.max(e.1)));
        assert_eq!(bridges, vec![(2, 3)]);
        assert_eq!(cuts, vec![2, 3]);
    }

    #[test]
    fn random_vs_brute() {
        let mut rng = StdRng::seed_from_u64(4);
        for _ in 0..500 {
            let n = rng.gen_range(1..9);
            let m = rng.gen_range(0..14);
            let mut adj = vec![vec![]; n];
            let mut edges = vec![];
            for _ in 0..m {
                let (u, v) = (rng.gen_range(0..n), rng.gen_range(0..n));
                adj[u].push(v);
                if u != v {
                    adj[v].push(u);
                }
                edges.push((u, v));
            }
            let base = components(n, &edges, usize::MAX, usize::MAX);
            let (bridges, cuts) = lowlink(&adj);

            let mut got: Vec<_> = bridges.iter().map(|&(u, v)| (u.min(v), u.max(v))).collect();
            got.sort();
            let mut expected: Vec<_> = (0..edges.len())
                .filter(|&i| components(n, &edges, i, usize::MAX) > base)
                .map(|i| (edges[i].0.min(edges[i].1), edges[i].0.max(edges[i].1)))
                .collect();
            expected.sort();
            assert_eq!(got, expected);

            // removing v leaves base - 1 + (pieces v's component splits into)
            let expected_cuts: Vec<_> = (0..n)
                .filter(|&v| components(n, &edges, usize::MAX, v) > base)
                .collect();
            assert_eq!(cuts, expected_cuts);
        }
    }
}
