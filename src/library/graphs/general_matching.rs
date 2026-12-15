use std::collections::VecDeque;

const NONE: usize = usize::MAX;

/// Maximum cardinality matching in a general undirected graph (Edmonds' Blossom algorithm).
/// 0-indexed, ignores self-loops, handles parallel edges.
/// Returns `(matching_size, mate)` where `mate[v] == Some(u)` iff `(u, v)` is matched. O(V^3).
pub fn general_matching(n: usize, edges: &[(usize, usize)]) -> (usize, Vec<Option<usize>>) {
    let mut adj = vec![vec![]; n];
    for &(u, v) in edges {
        if u != v {
            adj[u].push(v);
            adj[v].push(u);
        }
    }

    let mut mate = vec![NONE; n];
    let mut p = vec![NONE; n];
    let mut base: Vec<usize> = (0..n).collect();
    let mut used = vec![false; n];
    let mut blossom = vec![false; n];
    let mut q = VecDeque::new();

    for root in 0..n {
        if mate[root] != NONE {
            continue;
        }
        used.fill(false);
        p.fill(NONE);
        for i in 0..n {
            base[i] = i;
        }
        used[root] = true;
        q.clear();
        q.push_back(root);

        'bfs: while let Some(v) = q.pop_front() {
            for &to in &adj[v] {
                if base[v] == base[to] || mate[v] == to {
                    continue;
                }
                if to == root || (mate[to] != NONE && p[mate[to]] != NONE) {
                    let curbase = lca(v, to, &base, &p, &mate);
                    blossom.fill(false);
                    mark_path(v, curbase, to, &base, &mate, &mut p, &mut blossom);
                    mark_path(to, curbase, v, &base, &mate, &mut p, &mut blossom);
                    for i in 0..n {
                        if blossom[base[i]] {
                            base[i] = curbase;
                            if !used[i] {
                                used[i] = true;
                                q.push_back(i);
                            }
                        }
                    }
                } else if p[to] == NONE {
                    p[to] = v;
                    if mate[to] == NONE {
                        let mut cur = to;
                        while cur != NONE {
                            let pv = p[cur];
                            let nv = if pv == NONE { NONE } else { mate[pv] };
                            mate[cur] = pv;
                            mate[pv] = cur;
                            cur = nv;
                        }
                        break 'bfs;
                    }
                    let m = mate[to];
                    used[m] = true;
                    q.push_back(m);
                }
            }
        }
    }

    let mut size = 0usize;
    let mut res = vec![None; n];
    for i in 0..n {
        if mate[i] != NONE {
            res[i] = Some(mate[i]);
            if i < mate[i] {
                size += 1;
            }
        }
    }
    (size, res)
}

fn lca(mut a: usize, mut b: usize, base: &[usize], p: &[usize], mate: &[usize]) -> usize {
    let mut used = vec![false; base.len()];
    loop {
        a = base[a];
        used[a] = true;
        if mate[a] == NONE {
            break;
        }
        a = p[mate[a]];
    }
    loop {
        b = base[b];
        if used[b] {
            return b;
        }
        b = p[mate[b]];
    }
}

fn mark_path(
    mut v: usize,
    b: usize,
    mut children: usize,
    base: &[usize],
    mate: &[usize],
    p: &mut [usize],
    blossom: &mut [bool],
) {
    while base[v] != b {
        blossom[base[v]] = true;
        blossom[base[mate[v]]] = true;
        p[v] = children;
        children = mate[v];
        v = p[mate[v]];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_max_matching(n: usize, edges: &[(usize, usize)]) -> usize {
        let mut adj_mask = vec![0usize; n];
        for &(u, v) in edges {
            if u != v {
                adj_mask[u] |= 1 << v;
                adj_mask[v] |= 1 << u;
            }
        }
        let mut dp = vec![0usize; 1 << n];
        for mask in 1usize..(1 << n) {
            let u = mask.trailing_zeros() as usize;
            let rest = mask ^ (1 << u);
            let mut best = dp[rest];
            let mut cand = adj_mask[u] & rest;
            while cand != 0 {
                let v = cand.trailing_zeros() as usize;
                cand &= cand - 1;
                best = best.max(1 + dp[rest ^ (1 << v)]);
            }
            dp[mask] = best;
        }
        dp[(1 << n) - 1]
    }

    #[test]
    fn blossoms_and_petersen() {
        // Odd cycle of 5 + pendant edge forcing blossom contraction
        let edges = vec![(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (2, 5)];
        let (sz, mate) = general_matching(6, &edges);
        assert_eq!(sz, 3);
        assert!(mate.iter().all(|m| m.is_some()));

        // Petersen graph (10 vertices, has perfect matching of size 5)
        let mut petersen = Vec::new();
        for i in 0..5 {
            petersen.push((i, (i + 1) % 5));
            petersen.push((i, i + 5));
            petersen.push((5 + i, 5 + (i + 2) % 5));
        }
        let (sz_p, _) = general_matching(10, &petersen);
        assert_eq!(sz_p, 5);

        assert_eq!(general_matching(0, &[]), (0, vec![]));
    }

    #[test]
    fn random_vs_bitmask_dp() {
        let mut rng = StdRng::seed_from_u64(555);
        for _ in 0..400 {
            let n = rng.gen_range(1..=12);
            let m = rng.gen_range(0..=30);
            let mut edges = Vec::with_capacity(m);
            let mut has_edge = vec![vec![false; n]; n];
            for _ in 0..m {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                edges.push((u, v));
                if u != v {
                    has_edge[u][v] = true;
                    has_edge[v][u] = true;
                }
            }
            let (sz, mate) = general_matching(n, &edges);
            let expected = brute_max_matching(n, &edges);
            assert_eq!(sz, expected);

            let mut cnt = 0;
            for u in 0..n {
                if let Some(v) = mate[u] {
                    assert!(has_edge[u][v]);
                    assert_eq!(mate[v], Some(u));
                    cnt += 1;
                }
            }
            assert_eq!(cnt, 2 * sz);
        }
    }
}
