/// Eulerian trail or circuit on a 0-indexed directed graph (Hierholzer's algorithm).
/// Isolated vertices are allowed; handles self-loops and parallel edges.
/// If `src` is `Some(s)`, the walk must start at `s`. Returns `Some((vertices, edge_indices))`
/// covering every edge in `edges` exactly once, or `None` if no such walk exists. O(V + E).
pub fn euler_walk_directed(
    n: usize,
    edges: &[(usize, usize)],
    src: Option<usize>,
) -> Option<(Vec<usize>, Vec<usize>)> {
    if edges.is_empty() {
        if let Some(s) = src {
            return if s < n { Some((vec![s], vec![])) } else { None };
        }
        return Some(if n == 0 {
            (vec![], vec![])
        } else {
            (vec![0], vec![])
        });
    }
    let mut adj = vec![vec![]; n];
    let mut in_deg = vec![0usize; n];
    let mut out_deg = vec![0usize; n];
    for (eid, &(u, v)) in edges.iter().enumerate() {
        adj[u].push((v, eid));
        out_deg[u] += 1;
        in_deg[v] += 1;
    }
    let mut start_cand = None;
    let mut end_cand = None;
    for u in 0..n {
        if out_deg[u] == in_deg[u] + 1 {
            if start_cand.is_some() {
                return None;
            }
            start_cand = Some(u);
        } else if in_deg[u] == out_deg[u] + 1 {
            if end_cand.is_some() {
                return None;
            }
            end_cand = Some(u);
        } else if out_deg[u] != in_deg[u] {
            return None;
        }
    }
    let start = match (start_cand, src) {
        (Some(sc), Some(s)) if sc != s => return None,
        (Some(sc), _) => sc,
        (None, Some(s)) => {
            if s >= n || out_deg[s] == 0 {
                return None;
            }
            s
        }
        (None, None) => (0..n).find(|&u| out_deg[u] > 0)?,
    };

    let mut idx = vec![0usize; n];
    let mut stk = vec![(start, usize::MAX)];
    let mut verts = Vec::with_capacity(edges.len() + 1);
    let mut eids = Vec::with_capacity(edges.len());
    while let Some(&(u, _)) = stk.last() {
        if idx[u] < adj[u].len() {
            let (v, eid) = adj[u][idx[u]];
            idx[u] += 1;
            stk.push((v, eid));
        } else {
            let (u, eid) = stk.pop().unwrap();
            verts.push(u);
            if eid != usize::MAX {
                eids.push(eid);
            }
        }
    }
    if eids.len() != edges.len() {
        return None;
    }
    verts.reverse();
    eids.reverse();
    Some((verts, eids))
}

/// Eulerian trail or circuit on a 0-indexed undirected graph (Hierholzer's algorithm).
/// Isolated vertices are allowed; handles self-loops and parallel edges.
/// If `src` is `Some(s)`, the walk must start at `s`. Returns `Some((vertices, edge_indices))`
/// covering every edge in `edges` exactly once, or `None` if no such walk exists. O(V + E).
pub fn euler_walk_undirected(
    n: usize,
    edges: &[(usize, usize)],
    src: Option<usize>,
) -> Option<(Vec<usize>, Vec<usize>)> {
    if edges.is_empty() {
        if let Some(s) = src {
            return if s < n { Some((vec![s], vec![])) } else { None };
        }
        return Some(if n == 0 {
            (vec![], vec![])
        } else {
            (vec![0], vec![])
        });
    }
    let mut adj = vec![vec![]; n];
    for (eid, &(u, v)) in edges.iter().enumerate() {
        adj[u].push((v, eid));
        adj[v].push((u, eid));
    }
    let odd: Vec<usize> = (0..n).filter(|&u| adj[u].len() % 2 == 1).collect();
    let start = match (odd.len(), src) {
        (2, Some(s)) => {
            if s != odd[0] && s != odd[1] {
                return None;
            }
            s
        }
        (2, None) => odd[0],
        (0, Some(s)) => {
            if s >= n || adj[s].is_empty() {
                return None;
            }
            s
        }
        (0, None) => (0..n).find(|&u| !adj[u].is_empty())?,
        _ => return None,
    };

    let mut idx = vec![0usize; n];
    let mut used = vec![false; edges.len()];
    let mut stk = vec![(start, usize::MAX)];
    let mut verts = Vec::with_capacity(edges.len() + 1);
    let mut eids = Vec::with_capacity(edges.len());
    while let Some(&(u, _)) = stk.last() {
        while idx[u] < adj[u].len() && used[adj[u][idx[u]].1] {
            idx[u] += 1;
        }
        if idx[u] < adj[u].len() {
            let (v, eid) = adj[u][idx[u]];
            idx[u] += 1;
            used[eid] = true;
            stk.push((v, eid));
        } else {
            let (u, eid) = stk.pop().unwrap();
            verts.push(u);
            if eid != usize::MAX {
                eids.push(eid);
            }
        }
    }
    if eids.len() != edges.len() {
        return None;
    }
    verts.reverse();
    eids.reverse();
    Some((verts, eids))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn verify_directed(
        n: usize,
        edges: &[(usize, usize)],
        src: Option<usize>,
        res: &(Vec<usize>, Vec<usize>),
    ) {
        let (verts, eids) = res;
        assert_eq!(verts.len(), edges.len() + 1);
        assert_eq!(eids.len(), edges.len());
        if let Some(s) = src {
            assert_eq!(verts[0], s);
        }
        assert!(verts[0] < n);
        let mut seen = vec![false; edges.len()];
        for (i, &eid) in eids.iter().enumerate() {
            assert!(!seen[eid]);
            seen[eid] = true;
            assert_eq!(edges[eid], (verts[i], verts[i + 1]));
        }
    }

    fn verify_undirected(
        n: usize,
        edges: &[(usize, usize)],
        src: Option<usize>,
        res: &(Vec<usize>, Vec<usize>),
    ) {
        let (verts, eids) = res;
        assert_eq!(verts.len(), edges.len() + 1);
        assert_eq!(eids.len(), edges.len());
        if let Some(s) = src {
            assert_eq!(verts[0], s);
        }
        assert!(verts[0] < n);
        let mut seen = vec![false; edges.len()];
        for (i, &eid) in eids.iter().enumerate() {
            assert!(!seen[eid]);
            seen[eid] = true;
            let (u, v) = edges[eid];
            assert!((u == verts[i] && v == verts[i + 1]) || (v == verts[i] && u == verts[i + 1]));
        }
    }

    #[test]
    fn small_cases() {
        // Self-loops, parallel edges, isolated vertex 0
        let d_edges = vec![(1, 1), (1, 2), (2, 1), (1, 2)];
        let res = euler_walk_directed(3, &d_edges, None).unwrap();
        verify_directed(3, &d_edges, None, &res);
        assert_eq!(euler_walk_directed(3, &d_edges, Some(0)), None);
        assert_eq!(euler_walk_directed(3, &d_edges, Some(2)), None);

        let u_edges = vec![(1, 1), (1, 2), (1, 2)];
        let resu = euler_walk_undirected(3, &u_edges, None).unwrap();
        verify_undirected(3, &u_edges, None, &resu);
        assert_eq!(euler_walk_undirected(3, &u_edges, Some(0)), None);
    }

    #[test]
    fn random_walks_and_non_walks() {
        let mut rng = StdRng::seed_from_u64(106);
        for _ in 0..400 {
            let n = rng.gen_range(1..8);
            let m = rng.gen_range(0..16);
            // Generate a guaranteed Eulerian walk and shuffle edges
            let mut cur = rng.gen_range(0..n);
            let start = cur;
            let mut edges = Vec::with_capacity(m);
            for _ in 0..m {
                let nxt = rng.gen_range(0..n);
                edges.push((cur, nxt));
                cur = nxt;
            }
            for i in (1..edges.len()).rev() {
                let j = rng.gen_range(0..=i);
                edges.swap(i, j);
            }
            let src = if m == 0 || cur == start {
                if rng.gen_bool(0.5) {
                    Some(start)
                } else {
                    None
                }
            } else {
                Some(start)
            };
            let res_d = euler_walk_directed(n, &edges, src).unwrap();
            verify_directed(n, &edges, src, &res_d);

            let res_u = euler_walk_undirected(n, &edges, src).unwrap();
            verify_undirected(n, &edges, src, &res_u);
        }

        // Disconnected components with edges must return None
        let disc = vec![(0, 1), (1, 0), (2, 3), (3, 2)];
        assert_eq!(euler_walk_directed(4, &disc, None), None);
        assert_eq!(euler_walk_undirected(4, &disc, None), None);
    }
}
