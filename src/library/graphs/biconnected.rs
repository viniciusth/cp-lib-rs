/// 2-edge-connected components and bridge tree of an undirected graph (iterative Tarjan).
/// `adj` is 0-indexed with each edge present in both directions; handles parallel edges and self-loops.
/// Returns `(comp_id, bridge_tree)` where `bridge_tree` is a forest over `0..num_comps`. O(V + E).
pub fn two_edge_components(adj: &[Vec<usize>]) -> (Vec<usize>, Vec<Vec<usize>>) {
    const NONE: usize = usize::MAX;
    let n = adj.len();
    let mut tin = vec![NONE; n];
    let mut low = vec![0; n];
    let mut comp_id = vec![NONE; n];
    let mut stk = Vec::new();
    let mut bridges = Vec::new();
    let mut call: Vec<(usize, usize, usize, bool)> = Vec::new();
    let (mut timer, mut k) = (0, 0);
    for s in 0..n {
        if tin[s] != NONE {
            continue;
        }
        tin[s] = timer;
        low[s] = timer;
        timer += 1;
        stk.push(s);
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
                    stk.push(v);
                    call.push((v, u, 0, false));
                } else {
                    low[u] = low[u].min(tin[v]);
                }
                continue;
            }
            if p != NONE {
                low[p] = low[p].min(low[u]);
            }
            if low[u] == tin[u] {
                loop {
                    let w = stk.pop().unwrap();
                    comp_id[w] = k;
                    if w == u {
                        break;
                    }
                }
                k += 1;
                if p != NONE {
                    bridges.push((p, u));
                }
            }
        }
    }
    let mut bridge_tree = vec![vec![]; k];
    for (u, v) in bridges {
        let cu = comp_id[u];
        let cv = comp_id[v];
        bridge_tree[cu].push(cv);
        bridge_tree[cv].push(cu);
    }
    (comp_id, bridge_tree)
}

/// Block-cut tree (vertex-biconnected components) of an undirected graph (iterative Tarjan).
/// `adj` is 0-indexed with each edge present in both directions; handles parallel edges and self-loops.
/// Isolated vertices (or vertices with only self-loops) form singleton blocks `[v]`.
/// Returns `(blocks, bct_adj, is_cut)` where nodes `0..n` are original vertices and `n..n + blocks.len()`
/// are block nodes in the bipartite forest `bct_adj`. O(V + E).
pub fn block_cut_tree(adj: &[Vec<usize>]) -> (Vec<Vec<usize>>, Vec<Vec<usize>>, Vec<bool>) {
    const NONE: usize = usize::MAX;
    let n = adj.len();
    let mut tin = vec![NONE; n];
    let mut low = vec![0; n];
    let mut is_cut = vec![false; n];
    let mut blocks = Vec::new();
    let mut stk = Vec::new();
    let mut call: Vec<(usize, usize, usize)> = Vec::new();
    let mut timer = 0;
    for s in 0..n {
        if tin[s] != NONE {
            continue;
        }
        tin[s] = timer;
        low[s] = timer;
        timer += 1;
        stk.push(s);
        let mut root_children = 0;
        call.push((s, NONE, 0));
        while let Some((u, p, i)) = call.pop() {
            if i < adj[u].len() {
                call.push((u, p, i + 1));
                let v = adj[u][i];
                if tin[v] == NONE {
                    tin[v] = timer;
                    low[v] = timer;
                    timer += 1;
                    stk.push(v);
                    if u == s {
                        root_children += 1;
                    }
                    call.push((v, u, 0));
                } else {
                    low[u] = low[u].min(tin[v]);
                }
                continue;
            }
            if p != NONE {
                low[p] = low[p].min(low[u]);
                if low[u] >= tin[p] {
                    if p != s {
                        is_cut[p] = true;
                    }
                    let mut block = Vec::new();
                    loop {
                        let w = stk.pop().unwrap();
                        block.push(w);
                        if w == u {
                            break;
                        }
                    }
                    block.push(p);
                    blocks.push(block);
                }
            } else {
                if root_children == 0 {
                    stk.pop();
                    blocks.push(vec![s]);
                } else {
                    stk.pop();
                }
                if root_children > 1 {
                    is_cut[s] = true;
                }
            }
        }
    }
    let mut bct_adj = vec![vec![]; n + blocks.len()];
    for (b, block) in blocks.iter().enumerate() {
        for &v in block {
            bct_adj[v].push(n + b);
            bct_adj[n + b].push(v);
        }
    }
    (blocks, bct_adj, is_cut)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::graphs::lowlink::lowlink;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn is_tree_forest(adj: &[Vec<usize>]) -> bool {
        let n = adj.len();
        let mut vis = vec![false; n];
        for s in 0..n {
            if vis[s] {
                continue;
            }
            let mut stk = vec![(s, usize::MAX)];
            vis[s] = true;
            while let Some((u, p)) = stk.pop() {
                for &v in &adj[u] {
                    if v == p {
                        continue;
                    }
                    if vis[v] {
                        return false;
                    }
                    vis[v] = true;
                    stk.push((v, u));
                }
            }
        }
        true
    }

    #[test]
    fn small_2ecc_and_bct() {
        // 0-1-2-0 triangle, bridge 2-3, double edge 3-4, isolated 5
        let adj = vec![
            vec![1, 2],
            vec![0, 2],
            vec![0, 1, 3],
            vec![2, 4, 4],
            vec![3, 3],
            vec![],
        ];
        let (comp, tree) = two_edge_components(&adj);
        assert_eq!(comp[0], comp[1]);
        assert_eq!(comp[1], comp[2]);
        assert_eq!(comp[3], comp[4]);
        assert_ne!(comp[0], comp[3]);
        assert_ne!(comp[5], comp[0]);
        assert_ne!(comp[5], comp[3]);
        assert_eq!(tree[comp[0]], vec![comp[3]]);
        assert_eq!(tree[comp[3]], vec![comp[0]]);
        assert!(tree[comp[5]].is_empty());

        let (blocks, bct, is_cut) = block_cut_tree(&adj);
        assert_eq!(is_cut, vec![false, false, true, true, false, false]);
        assert_eq!(blocks.len(), 4); // {0,1,2}, {2,3}, {3,4}, {5}
        assert!(is_tree_forest(&bct));
    }

    #[test]
    fn random_vs_lowlink_and_brute() {
        let mut rng = StdRng::seed_from_u64(105);
        for _ in 0..400 {
            let n = rng.gen_range(1..10);
            let m = rng.gen_range(0..18);
            let mut adj = vec![vec![]; n];
            let mut edges = Vec::with_capacity(m);
            for _ in 0..m {
                let (u, v) = (rng.gen_range(0..n), rng.gen_range(0..n));
                adj[u].push(v);
                if u != v {
                    adj[v].push(u);
                }
                edges.push((u, v));
            }

            let (bridges, cuts) = lowlink(&adj);
            let (comp, tree) = two_edge_components(&adj);
            assert!(is_tree_forest(&tree));
            let k = tree.len();
            assert!(comp.iter().all(|&c| c < k));
            let tree_edges: usize = tree.iter().map(|e| e.len()).sum::<usize>() / 2;
            assert_eq!(tree_edges, bridges.len());

            // Check that bridge removals disconnect endpoints and non-bridge edges keep endpoints in same comp
            let mut bridge_set: Vec<_> =
                bridges.iter().map(|&(u, v)| (u.min(v), u.max(v))).collect();
            bridge_set.sort();
            for &(u, v) in &edges {
                let key = (u.min(v), u.max(v));
                if bridge_set.binary_search(&key).is_ok() {
                    assert_ne!(comp[u], comp[v]);
                } else {
                    assert_eq!(comp[u], comp[v]);
                }
            }

            let (blocks, bct, is_cut) = block_cut_tree(&adj);
            assert!(is_tree_forest(&bct));
            let got_cuts: Vec<usize> = (0..n).filter(|&v| is_cut[v]).collect();
            assert_eq!(got_cuts, cuts);

            // Every vertex appears in >= 1 block, cut vertices in >= 2, non-cut in == 1
            let mut deg_in_bct = vec![0; n];
            for b in &blocks {
                let mut sorted = b.clone();
                sorted.sort();
                sorted.dedup();
                assert_eq!(sorted.len(), b.len()); // no duplicate vertices in a block
                for &v in b {
                    deg_in_bct[v] += 1;
                }
            }
            for v in 0..n {
                assert_eq!(bct[v].len(), deg_in_bct[v]);
                assert_eq!(deg_in_bct[v] > 1, is_cut[v]);
                assert!(deg_in_bct[v] >= 1);
            }
            // Every edge lies inside a single block
            for &(u, v) in &edges {
                assert!(blocks.iter().any(|b| b.contains(&u) && b.contains(&v)));
            }
        }
    }
}
