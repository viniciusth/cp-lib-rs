/// Encodes a 0-indexed labeled tree (`n >= 2`) into its Prüfer sequence of length `n - 2`.
/// O(n).
pub fn prufer_encode(adj: &[Vec<usize>]) -> Vec<usize> {
    let n = adj.len();
    assert!(n >= 2, "Prufer code requires n >= 2");

    let mut parent = vec![usize::MAX; n];
    let mut stack = vec![(n - 1, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        parent[u] = p;
        for &v in &adj[u] {
            if v != p {
                stack.push((v, u));
            }
        }
    }

    let mut deg: Vec<usize> = adj.iter().map(|e| e.len()).collect();
    let mut ptr = 0;
    while deg[ptr] != 1 {
        ptr += 1;
    }
    let mut leaf = ptr;

    let mut code = Vec::with_capacity(n - 2);
    for _ in 0..n - 2 {
        let p = parent[leaf];
        code.push(p);
        deg[p] -= 1;
        if deg[p] == 1 && p < ptr {
            leaf = p;
        } else {
            ptr += 1;
            while deg[ptr] != 1 {
                ptr += 1;
            }
            leaf = ptr;
        }
    }
    code
}

/// Decodes a Prüfer sequence `code` of length `n - 2` (`0 <= code[i] < n`)
/// into the `n - 1` edges of the 0-indexed labeled tree (`n >= 2`). O(n).
pub fn prufer_decode(code: &[usize]) -> Vec<(usize, usize)> {
    let n = code.len() + 2;
    let mut deg = vec![1usize; n];
    for &x in code {
        assert!(x < n);
        deg[x] += 1;
    }

    let mut ptr = 0;
    while deg[ptr] != 1 {
        ptr += 1;
    }
    let mut leaf = ptr;

    let mut edges = Vec::with_capacity(n - 1);
    for &v in code {
        edges.push((leaf, v));
        deg[leaf] -= 1;
        deg[v] -= 1;
        if deg[v] == 1 && v < ptr {
            leaf = v;
        } else {
            ptr += 1;
            while deg[ptr] != 1 {
                ptr += 1;
            }
            leaf = ptr;
        }
    }
    edges.push((leaf, n - 1));
    edges
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn edges_to_adj(n: usize, edges: &[(usize, usize)]) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for &(u, v) in edges {
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    fn canonical_edges(edges: &[(usize, usize)]) -> Vec<(usize, usize)> {
        let mut res: Vec<(usize, usize)> =
            edges.iter().map(|&(u, v)| (u.min(v), u.max(v))).collect();
        res.sort_unstable();
        res
    }

    fn encode_brute(adj: &[Vec<usize>]) -> Vec<usize> {
        let n = adj.len();
        let mut deg: Vec<usize> = adj.iter().map(|e| e.len()).collect();
        let mut removed = vec![false; n];
        let mut code = Vec::with_capacity(n - 2);
        for _ in 0..n - 2 {
            let leaf = (0..n).find(|&u| !removed[u] && deg[u] == 1).unwrap();
            let nb = adj[leaf].iter().copied().find(|&v| !removed[v]).unwrap();
            code.push(nb);
            removed[leaf] = true;
            deg[nb] -= 1;
        }
        code
    }

    #[test]
    fn n_equals_2_and_exhaustive_small() {
        let edges2 = prufer_decode(&[]);
        assert_eq!(edges2, vec![(0, 1)]);
        assert_eq!(
            prufer_encode(&edges_to_adj(2, &edges2)),
            Vec::<usize>::new()
        );

        // Exhaustively verify all 5^3 = 125 trees on 5 vertices
        for a in 0..5 {
            for b in 0..5 {
                for c in 0..5 {
                    let code = vec![a, b, c];
                    let edges = prufer_decode(&code);
                    let adj = edges_to_adj(5, &edges);
                    assert_eq!(prufer_encode(&adj), code);
                    assert_eq!(encode_brute(&adj), code);
                }
            }
        }
    }

    #[test]
    fn random_roundtrip_vs_brute() {
        let mut rng = StdRng::seed_from_u64(909);
        for _ in 0..200 {
            let n = rng.gen_range(2..60);
            let code: Vec<usize> = (0..n - 2).map(|_| rng.gen_range(0..n)).collect();
            let edges = prufer_decode(&code);
            let adj = edges_to_adj(n, &edges);
            assert_eq!(prufer_encode(&adj), code);
            assert_eq!(encode_brute(&adj), code);

            // Also generate a random tree directly and check decode(encode(T)) == T
            let mut orig_edges = Vec::with_capacity(n - 1);
            for v in 1..n {
                let u = rng.gen_range(0..v);
                orig_edges.push((u, v));
            }
            let orig_adj = edges_to_adj(n, &orig_edges);
            let c = prufer_encode(&orig_adj);
            assert_eq!(c, encode_brute(&orig_adj));
            let decoded = prufer_decode(&c);
            assert_eq!(canonical_edges(&decoded), canonical_edges(&orig_edges));
        }
    }
}
