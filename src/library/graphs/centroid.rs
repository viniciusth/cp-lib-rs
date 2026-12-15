/// Finds the 1 or 2 centroids of a 0-indexed tree (vertices whose removal leaves
/// every component of size <= n / 2), returned in ascending vertex order. O(n).
pub fn find_centroids(adj: &[Vec<usize>]) -> Vec<usize> {
    let n = adj.len();
    if n == 0 {
        return Vec::new();
    }
    let mut parent = vec![usize::MAX; n];
    let mut order = Vec::with_capacity(n);
    let mut stack = vec![(0usize, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        parent[u] = p;
        order.push(u);
        for &v in &adj[u] {
            if v != p {
                stack.push((v, u));
            }
        }
    }

    let mut sub = vec![1usize; n];
    for &u in order.iter().rev() {
        if parent[u] != usize::MAX {
            sub[parent[u]] += sub[u];
        }
    }

    let mut centroids = Vec::new();
    for u in 0..n {
        let mut max_part = n - sub[u];
        for &v in &adj[u] {
            if v != parent[u] {
                max_part = max_part.max(sub[v]);
            }
        }
        if max_part * 2 <= n {
            centroids.push(u);
        }
    }
    centroids
}

/// Iterative (stack-safe) centroid decomposition on a 0-indexed unweighted tree.
/// Processes each unordered vertex pair `(x, y)` once at its centroid-tree LCA via `run`.
pub struct CentroidDecomp {
    adj: Vec<Vec<usize>>,
}

impl CentroidDecomp {
    /// Stores the tree adjacency list for centroid decomposition.
    pub fn new(adj: &[Vec<usize>]) -> Self {
        Self { adj: adj.to_vec() }
    }

    /// Runs context-passing centroid decomposition in O(n log n * P).
    /// At each centroid `c`: calls `ctx = init(c)`, then for each non-removed child
    /// subtree collects `local = collect(u, parent, depth)` in parent-before-child order
    /// (`depth >= 1`, `parent == c` at depth 1), runs `query(&entry, &ctx)` against `c`
    /// and prior subtrees, then merges via `merge(&mut ctx, local)`.
    pub fn run<S, E, Init, Collect, Query, Merge>(
        &self,
        mut init: Init,
        mut collect: Collect,
        mut query: Query,
        mut merge: Merge,
    ) where
        Init: FnMut(usize) -> S,
        Collect: FnMut(usize, usize, usize) -> E,
        Query: FnMut(&E, &S),
        Merge: FnMut(&mut S, Vec<E>),
    {
        let n = self.adj.len();
        if n == 0 {
            return;
        }
        let mut removed = vec![false; n];
        let mut sub = vec![0usize; n];
        let mut parent = vec![usize::MAX; n];
        let mut order = Vec::new();
        let mut dfs_stack = Vec::new();
        let mut comp_stack = Vec::new();
        let mut roots = Vec::new();

        for start_root in 0..n {
            if removed[start_root] {
                continue;
            }
            roots.push(start_root);
            while let Some(start) = roots.pop() {
                if removed[start] {
                    continue;
                }
                order.clear();
                dfs_stack.push((start, usize::MAX));
                while let Some((u, p)) = dfs_stack.pop() {
                    parent[u] = p;
                    order.push(u);
                    for &v in &self.adj[u] {
                        if v != p && !removed[v] {
                            dfs_stack.push((v, u));
                        }
                    }
                }

                for &u in &order {
                    sub[u] = 1;
                }
                for &u in order.iter().rev() {
                    if parent[u] != usize::MAX {
                        sub[parent[u]] += sub[u];
                    }
                }

                let total = sub[start];
                let mut c = start;
                loop {
                    let mut next = usize::MAX;
                    for &v in &self.adj[c] {
                        if v != parent[c] && !removed[v] && sub[v] * 2 > total {
                            next = v;
                            break;
                        }
                    }
                    if next == usize::MAX {
                        break;
                    }
                    c = next;
                }

                let mut ctx = init(c);
                for &nb in &self.adj[c] {
                    if removed[nb] {
                        continue;
                    }
                    let mut local = Vec::new();
                    comp_stack.push((nb, c, 1usize));
                    while let Some((u, p, d)) = comp_stack.pop() {
                        local.push(collect(u, p, d));
                        for &v in &self.adj[u] {
                            if v != p && !removed[v] {
                                comp_stack.push((v, u, d + 1));
                            }
                        }
                    }
                    for entry in &local {
                        query(entry, &ctx);
                    }
                    merge(&mut ctx, local);
                    roots.push(nb);
                }
                removed[c] = true;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::HashMap;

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
    fn small_centroids() {
        // 0 - 1 - 2 - 3 -> centroids 1, 2
        let adj = vec![vec![1], vec![0, 2], vec![1, 3], vec![2]];
        assert_eq!(find_centroids(&adj), vec![1, 2]);
        // 0 - 1 - 2 -> centroid 1
        assert_eq!(find_centroids(&[vec![1], vec![0, 2], vec![1]]), vec![1]);
        assert_eq!(find_centroids(&[vec![]]), vec![0]);
    }

    #[test]
    fn random_centroids_vs_brute() {
        let mut rng = StdRng::seed_from_u64(505);
        for _ in 0..150 {
            let n = rng.gen_range(1..40);
            let adj = random_tree(&mut rng, n);
            let mut want = Vec::new();
            for c in 0..n {
                let mut seen = vec![false; n];
                seen[c] = true;
                let mut max_comp = 0;
                for &nb in &adj[c] {
                    let mut sz = 0;
                    let mut stk = vec![nb];
                    seen[nb] = true;
                    while let Some(u) = stk.pop() {
                        sz += 1;
                        for &v in &adj[u] {
                            if !seen[v] {
                                seen[v] = true;
                                stk.push(v);
                            }
                        }
                    }
                    max_comp = max_comp.max(sz);
                }
                if max_comp * 2 <= n {
                    want.push(c);
                }
            }
            assert_eq!(find_centroids(&adj), want);
        }
    }

    #[test]
    fn distance_count_vs_brute() {
        let mut rng = StdRng::seed_from_u64(506);
        for _ in 0..150 {
            let n = rng.gen_range(1..45);
            let adj = random_tree(&mut rng, n);
            let k = rng.gen_range(1..n.max(2));

            let cd = CentroidDecomp::new(&adj);
            let mut got = 0usize;
            cd.run(
                |_c| {
                    let mut cnt = HashMap::new();
                    cnt.insert(0usize, 1usize);
                    cnt
                },
                |_u, _p, d| d,
                |&d, ctx| {
                    if d <= k {
                        if let Some(&c) = ctx.get(&(k - d)) {
                            got += c;
                        }
                    }
                },
                |ctx, local| {
                    for d in local {
                        *ctx.entry(d).or_insert(0) += 1;
                    }
                },
            );

            let mut want = 0usize;
            for s in 0..n {
                let mut dist = vec![usize::MAX; n];
                dist[s] = 0;
                let mut stk = vec![s];
                while let Some(u) = stk.pop() {
                    for &v in &adj[u] {
                        if dist[v] == usize::MAX {
                            dist[v] = dist[u] + 1;
                            if v > s && dist[v] == k {
                                want += 1;
                            }
                            stk.push(v);
                        }
                    }
                }
            }
            assert_eq!(got, want);
        }
    }
}
