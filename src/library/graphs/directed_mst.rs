use crate::library::structures::dsu::RollbackDSU;

const NONE: usize = usize::MAX;

#[derive(Clone, Copy)]
struct Node {
    u: usize,
    v: usize,
    w: i64,
    lazy: i64,
    l: usize,
    r: usize,
}

fn push(nodes: &mut [Node], a: usize) {
    let lz = nodes[a].lazy;
    if lz != 0 {
        nodes[a].w += lz;
        if nodes[a].l != NONE {
            nodes[nodes[a].l].lazy += lz;
        }
        if nodes[a].r != NONE {
            nodes[nodes[a].r].lazy += lz;
        }
        nodes[a].lazy = 0;
    }
}

fn merge(nodes: &mut [Node], mut a: usize, mut b: usize) -> usize {
    if a == NONE {
        return b;
    }
    if b == NONE {
        return a;
    }
    let mut head = NONE;
    let mut prev = NONE;
    while a != NONE && b != NONE {
        push(nodes, a);
        push(nodes, b);
        if nodes[a].w > nodes[b].w {
            std::mem::swap(&mut a, &mut b);
        }
        let next_a = nodes[a].r;
        nodes[a].r = nodes[a].l;
        nodes[a].l = NONE;
        if prev == NONE {
            head = a;
        } else {
            nodes[prev].l = a;
        }
        prev = a;
        a = next_a;
    }
    let rem = if a != NONE { a } else { b };
    nodes[prev].l = rem;
    head
}

fn pop(nodes: &mut [Node], root: &mut usize) -> Node {
    let top = *root;
    push(nodes, top);
    let res = nodes[top];
    *root = merge(nodes, res.l, res.r);
    res
}

/// Minimum directed spanning tree / arborescence (Chu-Liu/Edmonds) rooted at `root`.
/// 0-indexed directed edges `(u, v, weight)`; handles parallel edges, self-loops, and negative weights.
/// Returns `Some((total_weight, par))` with `par[root] = usize::MAX`, or `None` if not all vertices
/// are reachable from `root`. O(E log V).
pub fn directed_mst(
    n: usize,
    root: usize,
    edges: &[(usize, usize, i64)],
) -> Option<(i64, Vec<usize>)> {
    if n == 0 || root >= n {
        return None;
    }
    let mut nodes = Vec::with_capacity(edges.len());
    let mut heap = vec![NONE; n];
    for &(u, v, w) in edges {
        if u == v || v == root {
            continue;
        }
        let id = nodes.len();
        nodes.push(Node {
            u,
            v,
            w,
            lazy: 0,
            l: NONE,
            r: NONE,
        });
        heap[v] = merge(&mut nodes, heap[v], id);
    }

    let mut dsu = RollbackDSU::new(n);
    let mut merges = 0usize;
    let mut seen = vec![NONE; n];
    seen[root] = root;
    let mut ans = 0i64;
    let mut in_edge = vec![(0usize, 0usize); n];
    let mut selected: Vec<Option<(usize, usize)>> = vec![None; n];
    let mut cycs: Vec<(usize, usize, Vec<(usize, (usize, usize))>)> = Vec::new();
    let mut path: Vec<usize> = Vec::new();

    for s in 0..n {
        let mut u = s;
        path.clear();
        while seen[u] == NONE {
            let e = loop {
                if heap[u] == NONE {
                    return None;
                }
                let cand = pop(&mut nodes, &mut heap[u]);
                if dsu.find(cand.u) != u {
                    break cand;
                }
            };
            ans += e.w;
            if heap[u] != NONE {
                nodes[heap[u]].lazy -= e.w;
            }
            in_edge[u] = (e.u, e.v);
            seen[u] = s;
            path.push(u);
            u = dsu.find(e.u);
            if seen[u] == s {
                let mut cyc_nodes = Vec::new();
                while let Some(w) = path.pop() {
                    cyc_nodes.push(w);
                    if w == u {
                        break;
                    }
                }
                let t_before = merges;
                let mut merged_heap = NONE;
                let mut cyc_edges = Vec::with_capacity(cyc_nodes.len());
                for &w in &cyc_nodes {
                    cyc_edges.push((w, in_edge[w]));
                    let h = std::mem::replace(&mut heap[w], NONE);
                    merged_heap = merge(&mut nodes, merged_heap, h);
                }
                for &w in &cyc_nodes[1..] {
                    dsu.merge(cyc_nodes[0], w);
                    merges += 1;
                }
                let rep = dsu.find(cyc_nodes[0]);
                heap[rep] = merged_heap;
                seen[rep] = NONE;
                cycs.push((rep, t_before, cyc_edges));
                u = rep;
            }
        }
        for w in path.drain(..) {
            selected[w] = Some(in_edge[w]);
        }
    }

    for (rep, t_before, cyc_edges) in cycs.into_iter().rev() {
        dsu.rollback(merges - t_before);
        merges = t_before;
        let outer = selected[rep].take().unwrap();
        let hit = dsu.find(outer.1);
        for (w, ce) in cyc_edges {
            selected[w] = Some(if w == hit { outer } else { ce });
        }
    }

    let mut par = vec![NONE; n];
    for v in 0..n {
        if v != root {
            par[v] = selected[v].unwrap().0;
        }
    }
    Some((ans, par))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn nested_cycles_and_unreachable() {
        // 0 -> 1 (10), 1 -> 2 (1), 2 -> 3 (1), 3 -> 1 (1), 0 -> 2 (5)
        // Best arborescence rooted at 0: 0->2 (5), 2->3 (1), 3->1 (1) => weight 7
        let edges = vec![(0, 1, 10), (1, 2, 1), (2, 3, 1), (3, 1, 1), (0, 2, 5)];
        let (w, par) = directed_mst(4, 0, &edges).unwrap();
        assert_eq!(w, 7);
        assert_eq!(par, vec![usize::MAX, 3, 0, 2]);

        assert_eq!(directed_mst(3, 0, &[(0, 1, 2)]), None);
    }

    #[test]
    fn random_vs_bruteforce() {
        let mut rng = StdRng::seed_from_u64(108);
        for _ in 0..300 {
            let n = rng.gen_range(1..7);
            let m = rng.gen_range(0..14);
            let root = rng.gen_range(0..n);
            let edges: Vec<_> = (0..m)
                .map(|_| {
                    (
                        rng.gen_range(0..n),
                        rng.gen_range(0..n),
                        rng.gen_range(-5..15),
                    )
                })
                .collect();

            // Brute force all parent choices for v != root
            let mut min_adj = vec![vec![None::<i64>; n]; n];
            for &(u, v, w) in &edges {
                if u != v && v != root {
                    min_adj[u][v] = Some(min_adj[u][v].map_or(w, |cur| cur.min(w)));
                }
            }

            let mut best = None::<i64>;
            let others: Vec<usize> = (0..n).filter(|&v| v != root).collect();
            let mut total_combos = 1usize;
            for _ in &others {
                total_combos *= n;
            }
            let mut par_cand = vec![usize::MAX; n];
            for mut code in 0..total_combos {
                let mut sum = 0i64;
                let mut ok = true;
                for &v in &others {
                    let p = code % n;
                    code /= n;
                    if let Some(w) = min_adj[p][v] {
                        par_cand[v] = p;
                        sum += w;
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                // Check all vertices reach root via par_cand
                let mut reaches_root = true;
                for &v in &others {
                    let mut cur = v;
                    let mut steps = 0;
                    while cur != root && steps <= n {
                        cur = par_cand[cur];
                        steps += 1;
                    }
                    if cur != root {
                        reaches_root = false;
                        break;
                    }
                }
                if reaches_root {
                    best = Some(best.map_or(sum, |b| b.min(sum)));
                }
            }

            let got = directed_mst(n, root, &edges);
            assert_eq!(got.as_ref().map(|x| x.0), best);
            if let Some((w, par)) = got {
                assert_eq!(par[root], usize::MAX);
                let mut sum = 0i64;
                for &v in &others {
                    let p = par[v];
                    assert!(p < n && p != v);
                    sum += min_adj[p][v].unwrap();
                    let mut cur = v;
                    let mut steps = 0;
                    while cur != root && steps <= n {
                        cur = par[cur];
                        steps += 1;
                    }
                    assert_eq!(cur, root);
                }
                assert_eq!(sum, w);
            }
        }
    }
}
