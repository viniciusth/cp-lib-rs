use std::collections::HashMap;

use crate::library::graphs::centroid::find_centroids;

fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

fn rooted_order(adj: &[Vec<usize>], root: usize) -> (Vec<usize>, Vec<usize>) {
    let n = adj.len();
    let mut parent = vec![usize::MAX; n];
    let mut order = Vec::with_capacity(n);
    let mut stack = vec![(root, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        parent[u] = p;
        order.push(u);
        for &v in &adj[u] {
            if v != p {
                stack.push((v, u));
            }
        }
    }
    (parent, order)
}

/// Deterministic, label-invariant AHU structural hash (`u64`) for a 0-indexed rooted tree.
/// Isomorphic rooted trees always produce the same hash; distinct trees collide with ~2^-64
/// probability. O(n log n).
pub fn rooted_tree_hash(adj: &[Vec<usize>], root: usize) -> u64 {
    assert!(root < adj.len());
    let n = adj.len();
    let (parent, order) = rooted_order(adj, root);
    let mut hash = vec![0u64; n];
    let mut sub = vec![1usize; n];
    let mut children = Vec::new();

    for &u in order.iter().rev() {
        children.clear();
        for &v in &adj[u] {
            if v != parent[u] {
                sub[u] += sub[v];
                children.push(hash[v]);
            }
        }
        children.sort_unstable();
        let mut h = splitmix64(0x517c_c1b7_2722_0a95u64 ^ (children.len() as u64));
        for &c in &children {
            h = splitmix64(h.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ c.wrapping_add(1));
        }
        hash[u] = splitmix64(h ^ (sub[u] as u64).wrapping_mul(0x94d0_49bb_1331_11eb));
    }
    hash[root]
}

fn ahu_canonical_id(
    adj: &[Vec<usize>],
    root: usize,
    map: &mut HashMap<Vec<usize>, usize>,
) -> usize {
    let n = adj.len();
    let (parent, order) = rooted_order(adj, root);
    let mut id = vec![0usize; n];
    let mut children = Vec::new();

    for &u in order.iter().rev() {
        children.clear();
        for &v in &adj[u] {
            if v != parent[u] {
                children.push(id[v]);
            }
        }
        children.sort_unstable();
        id[u] = if let Some(&existing) = map.get(&children) {
            existing
        } else {
            let next = map.len();
            map.insert(children.clone(), next);
            next
        };
    }
    id[root]
}

/// Exact isomorphism check for two unrooted 0-indexed trees via centroids + AHU canonical IDs.
/// O(n log n).
pub fn are_trees_isomorphic(adj1: &[Vec<usize>], adj2: &[Vec<usize>]) -> bool {
    if adj1.len() != adj2.len() {
        return false;
    }
    if adj1.is_empty() {
        return true;
    }
    let c1 = find_centroids(adj1);
    let c2 = find_centroids(adj2);
    if c1.len() != c2.len() {
        return false;
    }
    let mut map = HashMap::new();
    let id1 = ahu_canonical_id(adj1, c1[0], &mut map);
    c2.iter()
        .any(|&r| ahu_canonical_id(adj2, r, &mut map) == id1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};

    fn random_tree(rng: &mut StdRng, n: usize) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for v in 1..n {
            let u = rng.gen_range(0..v);
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    fn relabel_tree(rng: &mut StdRng, adj: &[Vec<usize>]) -> (Vec<Vec<usize>>, Vec<usize>) {
        let n = adj.len();
        let mut perm: Vec<usize> = (0..n).collect();
        perm.shuffle(rng);
        let mut out = vec![vec![]; n];
        for u in 0..n {
            for &v in &adj[u] {
                out[perm[u]].push(perm[v]);
            }
        }
        for e in &mut out {
            e.shuffle(rng);
        }
        (out, perm)
    }

    fn is_iso_brute(adj1: &[Vec<usize>], adj2: &[Vec<usize>]) -> bool {
        let n = adj1.len();
        if n != adj2.len() {
            return false;
        }
        let mut mat1 = vec![vec![false; n]; n];
        let mut mat2 = vec![vec![false; n]; n];
        for u in 0..n {
            for &v in &adj1[u] {
                mat1[u][v] = true;
            }
            for &v in &adj2[u] {
                mat2[u][v] = true;
            }
        }
        let mut perm = vec![0usize; n];
        let mut used = vec![false; n];
        fn dfs(
            u: usize,
            n: usize,
            adj1: &[Vec<usize>],
            adj2: &[Vec<usize>],
            mat1: &[Vec<bool>],
            mat2: &[Vec<bool>],
            perm: &mut [usize],
            used: &mut [bool],
        ) -> bool {
            if u == n {
                return true;
            }
            for v in 0..n {
                if !used[v] && adj1[u].len() == adj2[v].len() {
                    let ok = (0..u).all(|prev| mat1[prev][u] == mat2[perm[prev]][v]);
                    if ok {
                        used[v] = true;
                        perm[u] = v;
                        if dfs(u + 1, n, adj1, adj2, mat1, mat2, perm, used) {
                            return true;
                        }
                        used[v] = false;
                    }
                }
            }
            false
        }
        dfs(0, n, adj1, adj2, &mat1, &mat2, &mut perm, &mut used)
    }

    #[test]
    fn rooted_hash_and_unrooted_iso() {
        let mut rng = StdRng::seed_from_u64(808);
        for _ in 0..200 {
            let n = rng.gen_range(1..30);
            let t1 = random_tree(&mut rng, n);
            let r1 = rng.gen_range(0..n);
            let (t2, perm) = relabel_tree(&mut rng, &t1);
            assert_eq!(rooted_tree_hash(&t1, r1), rooted_tree_hash(&t2, perm[r1]));
            assert!(are_trees_isomorphic(&t1, &t2));
        }
    }

    #[test]
    fn random_pairs_vs_brute() {
        let mut rng = StdRng::seed_from_u64(809);
        for _ in 0..300 {
            let n = rng.gen_range(1..=8);
            let t1 = random_tree(&mut rng, n);
            let t2 = random_tree(&mut rng, n);
            assert_eq!(are_trees_isomorphic(&t1, &t2), is_iso_brute(&t1, &t2));
        }
    }
}
