/// Builds the compressed virtual tree for a non-empty subset `nodes` of a 0-indexed tree.
/// `tin[u]` must be DFS entry times from a valid Euler tour, and `lca(u, v)` must return
/// the LCA in the original tree.
///
/// Deduplicates `nodes`, adds necessary LCAs, and returns `(virtual_root, edges)` where
/// `edges` are directed `(parent, child)` edges in O(k log k + k * T_lca).
pub fn build_virtual_tree(
    nodes: &[usize],
    tin: &[usize],
    lca: &impl Fn(usize, usize) -> usize,
) -> (usize, Vec<(usize, usize)>) {
    assert!(!nodes.is_empty());
    let mut vs = nodes.to_vec();
    vs.sort_unstable_by_key(|&u| tin[u]);
    vs.dedup();

    if vs.len() == 1 {
        return (vs[0], Vec::new());
    }

    let k = vs.len();
    for i in 0..k - 1 {
        vs.push(lca(vs[i], vs[i + 1]));
    }
    vs.sort_unstable_by_key(|&u| tin[u]);
    vs.dedup();

    let mut stk = vec![vs[0]];
    let mut edges = Vec::with_capacity(vs.len() - 1);
    for &u in &vs[1..] {
        while let Some(&top) = stk.last() {
            if lca(top, u) == top {
                break;
            }
            stk.pop();
        }
        let p = *stk.last().unwrap();
        edges.push((p, u));
        stk.push(u);
    }

    (vs[0], edges)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::graphs::binary_lifting::BinaryLifting;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::HashSet;

    fn random_tree(rng: &mut StdRng, n: usize) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for v in 1..n {
            let u = rng.gen_range(0..v);
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    #[test]
    fn single_and_duplicate_nodes() {
        let adj = vec![vec![1, 2], vec![0], vec![0]];
        let bl = BinaryLifting::new(&adj, 0);
        let (r, e) = build_virtual_tree(&[2, 2, 2], &bl.tin, &|u, v| bl.lca(u, v));
        assert_eq!(r, 2);
        assert!(e.is_empty());
    }

    #[test]
    fn random_virtual_trees_vs_brute() {
        let mut rng = StdRng::seed_from_u64(606);
        for _ in 0..200 {
            let n = rng.gen_range(1..40);
            let adj = random_tree(&mut rng, n);
            let root = rng.gen_range(0..n);
            let bl = BinaryLifting::new(&adj, root);

            let k = rng.gen_range(1..=n.min(12));
            let nodes: Vec<usize> = (0..k).map(|_| rng.gen_range(0..n)).collect();

            let (vroot, edges) = build_virtual_tree(&nodes, &bl.tin, &|u, v| bl.lca(u, v));

            // Expected vertex set = unique(nodes) U {lca(a, b) for all a, b in nodes}
            let mut want_verts: HashSet<usize> = nodes.iter().copied().collect();
            for &a in &nodes {
                for &b in &nodes {
                    want_verts.insert(bl.lca(a, b));
                }
            }
            let mut want_root = nodes[0];
            for &x in &want_verts {
                want_root = bl.lca(want_root, x);
            }
            assert_eq!(vroot, want_root);
            assert_eq!(edges.len(), want_verts.len() - 1);

            let mut got_verts = HashSet::new();
            got_verts.insert(vroot);
            for &(p, c) in &edges {
                assert!(bl.is_ancestor(p, c) && p != c);
                got_verts.insert(p);
                got_verts.insert(c);
                // No vertex in want_verts lies strictly between p and c
                for &z in &want_verts {
                    if z != p && z != c {
                        assert!(!(bl.is_ancestor(p, z) && bl.is_ancestor(z, c)));
                    }
                }
            }
            assert_eq!(got_verts, want_verts);
        }
    }
}
