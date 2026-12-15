/// 0-indexed Heavy-Light Decomposition via two iterative DFS passes.
/// `pos(u)` maps vertices to `[0, n)` with heavy chains contiguous (top-to-bottom)
/// and `[l, r) = subtree_range(u)` covering `u`'s entire subtree.
///
/// In `ordered_path_ranges(u, v) = (up, down)`, each `(l, r)` is half-open `[l, r)` with
/// `l < r` in top-to-bottom `pos` order: `up` segments are ordered from `u` toward LCA
/// (each `[l, r)` should be queried bottom-to-top, i.e. reversed), and `down` segments
/// are ordered from LCA toward `v` (each `[l, r)` queried top-to-bottom).
pub struct Hld {
    parent: Vec<usize>,
    depth: Vec<usize>,
    head: Vec<usize>,
    pos: Vec<usize>,
    tout: Vec<usize>,
    order: Vec<usize>,
}

impl Hld {
    /// Builds HLD for `adj` rooted at `root` in O(n).
    pub fn new(adj: &[Vec<usize>], root: usize) -> Self {
        let n = adj.len();
        assert!(root < n);
        let mut parent = vec![usize::MAX; n];
        let mut depth = vec![0; n];
        let mut bfs_order = Vec::with_capacity(n);
        let mut stack = vec![(root, usize::MAX)];
        while let Some((u, p)) = stack.pop() {
            parent[u] = p;
            bfs_order.push(u);
            for &v in &adj[u] {
                if v != p {
                    depth[v] = depth[u] + 1;
                    stack.push((v, u));
                }
            }
        }

        let mut size = vec![1usize; n];
        let mut heavy = vec![usize::MAX; n];
        for &u in bfs_order.iter().rev() {
            let mut best = 0;
            for &v in &adj[u] {
                if v != parent[u] {
                    size[u] += size[v];
                    if size[v] > best {
                        best = size[v];
                        heavy[u] = v;
                    }
                }
            }
        }

        let mut head = vec![0; n];
        let mut pos = vec![0; n];
        let mut tout = vec![0; n];
        let mut order = Vec::with_capacity(n);
        let mut dfs = vec![(root, root, false)];
        while let Some((u, h, exit)) = dfs.pop() {
            if exit {
                tout[u] = order.len();
                continue;
            }
            head[u] = h;
            pos[u] = order.len();
            order.push(u);
            dfs.push((u, h, true));

            let hv = heavy[u];
            for &v in &adj[u] {
                if v != parent[u] && v != hv {
                    dfs.push((v, v, false));
                }
            }
            if hv != usize::MAX {
                dfs.push((hv, h, false));
            }
        }

        Self {
            parent,
            depth,
            head,
            pos,
            tout,
            order,
        }
    }

    /// 1D segment-tree position of vertex `u` in `0..n`.
    pub fn pos(&self, u: usize) -> usize {
        self.pos[u]
    }

    /// Half-open `[l, r)` range covering `u`'s entire subtree (`l == pos(u)`).
    pub fn subtree_range(&self, u: usize) -> (usize, usize) {
        (self.pos[u], self.tout[u])
    }

    /// Vertex at 1D position `i` (`order()[pos(u)] == u`).
    pub fn order(&self) -> &[usize] {
        &self.order
    }

    /// Depth of vertex `u` (0 for root).
    pub fn depth(&self, u: usize) -> usize {
        self.depth[u]
    }

    /// Parent of `u`, or `usize::MAX` for the root.
    pub fn parent(&self, u: usize) -> usize {
        self.parent[u]
    }

    /// Lowest common ancestor of `u` and `v` in O(log n).
    pub fn lca(&self, mut u: usize, mut v: usize) -> usize {
        while self.head[u] != self.head[v] {
            if self.depth[self.head[u]] > self.depth[self.head[v]] {
                u = self.parent[self.head[u]];
            } else {
                v = self.parent[self.head[v]];
            }
        }
        if self.depth[u] < self.depth[v] {
            u
        } else {
            v
        }
    }

    /// Half-open `[l, r)` ranges covering all vertices on the path between `u` and `v`
    /// (for commutative operations/updates).
    pub fn path_ranges(&self, u: usize, v: usize) -> Vec<(usize, usize)> {
        let (mut up, down) = self.ordered_path_ranges(u, v);
        up.extend(down);
        up
    }

    /// Directed vertex path ranges `(up_from_u_bottom_to_top, down_from_lca_top_to_bottom)`
    /// for non-commutative path queries from `u` to `v` (both endpoints inclusive).
    pub fn ordered_path_ranges(
        &self,
        mut u: usize,
        mut v: usize,
    ) -> (Vec<(usize, usize)>, Vec<(usize, usize)>) {
        let mut up = Vec::new();
        let mut down = Vec::new();
        while self.head[u] != self.head[v] {
            if self.depth[self.head[u]] >= self.depth[self.head[v]] {
                up.push((self.pos[self.head[u]], self.pos[u] + 1));
                u = self.parent[self.head[u]];
            } else {
                down.push((self.pos[self.head[v]], self.pos[v] + 1));
                v = self.parent[self.head[v]];
            }
        }
        if self.depth[u] >= self.depth[v] {
            up.push((self.pos[v], self.pos[u] + 1));
        } else {
            down.push((self.pos[u], self.pos[v] + 1));
        }
        down.reverse();
        (up, down)
    }

    /// 1D position for an edge `(u, v)`, stored at its deeper endpoint (`pos(root)` is unused).
    pub fn edge_pos(&self, u: usize, v: usize) -> usize {
        debug_assert!(self.parent[u] == v || self.parent[v] == u);
        if self.depth[u] > self.depth[v] {
            self.pos[u]
        } else {
            self.pos[v]
        }
    }

    /// Half-open `[l, r)` ranges covering all edges on the path between `u` and `v`
    /// (skips `pos(lca)`). Empty if `u == v`.
    pub fn path_ranges_edges(&self, u: usize, v: usize) -> Vec<(usize, usize)> {
        let (mut up, down) = self.ordered_path_ranges_edges(u, v);
        up.extend(down);
        up
    }

    /// Directed edge path ranges `(up_from_u_bottom_to_top, down_from_lca_top_to_bottom)`
    /// skipping `pos(lca)`. Empty if `u == v`.
    pub fn ordered_path_ranges_edges(
        &self,
        mut u: usize,
        mut v: usize,
    ) -> (Vec<(usize, usize)>, Vec<(usize, usize)>) {
        let mut up = Vec::new();
        let mut down = Vec::new();
        while self.head[u] != self.head[v] {
            if self.depth[self.head[u]] >= self.depth[self.head[v]] {
                up.push((self.pos[self.head[u]], self.pos[u] + 1));
                u = self.parent[self.head[u]];
            } else {
                down.push((self.pos[self.head[v]], self.pos[v] + 1));
                v = self.parent[self.head[v]];
            }
        }
        if self.depth[u] > self.depth[v] {
            up.push((self.pos[v] + 1, self.pos[u] + 1));
        } else if self.depth[v] > self.depth[u] {
            down.push((self.pos[u] + 1, self.pos[v] + 1));
        }
        down.reverse();
        (up, down)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::structures::segment_trees::{
        iterative_segtree::SegTree,
        lazy_add_sum::{LazyAddSum, SumVal},
        lazy_segtree::LazySegTree,
        monoid::{KadaneMonoid, KadaneVal, Monoid},
    };
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn random_tree(rng: &mut StdRng, n: usize) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; n];
        for v in 1..n {
            let u = rng.gen_range(0..v);
            adj[u].push(v);
            adj[v].push(u);
        }
        adj
    }

    fn path_nodes(adj: &[Vec<usize>], u: usize, v: usize) -> Vec<usize> {
        let n = adj.len();
        let mut parent = vec![usize::MAX; n];
        let mut stk = vec![u];
        parent[u] = u;
        while let Some(x) = stk.pop() {
            if x == v {
                break;
            }
            for &y in &adj[x] {
                if parent[y] == usize::MAX {
                    parent[y] = x;
                    stk.push(y);
                }
            }
        }
        let mut path = Vec::new();
        let mut cur = v;
        while cur != u {
            path.push(cur);
            cur = parent[cur];
        }
        path.push(u);
        path.reverse();
        path
    }

    fn subtree_nodes(adj: &[Vec<usize>], root: usize, target: usize) -> Vec<usize> {
        let mut parent = vec![usize::MAX; adj.len()];
        let mut stk = vec![(root, usize::MAX)];
        while let Some((u, p)) = stk.pop() {
            parent[u] = p;
            for &v in &adj[u] {
                if v != p {
                    stk.push((v, u));
                }
            }
        }
        let mut res = Vec::new();
        let mut stk = vec![target];
        while let Some(u) = stk.pop() {
            res.push(u);
            for &v in &adj[u] {
                if v != parent[u] {
                    stk.push(v);
                }
            }
        }
        res
    }

    #[derive(Copy, Clone, Debug, PartialEq, Eq)]
    struct BiKadane {
        fwd: KadaneVal,
        bwd: KadaneVal,
    }

    struct BiKadaneMonoid;

    impl Monoid for BiKadaneMonoid {
        type Val = BiKadane;

        fn id() -> Self::Val {
            BiKadane {
                fwd: KadaneMonoid::id(),
                bwd: KadaneMonoid::id(),
            }
        }

        fn op(a: Self::Val, b: Self::Val) -> Self::Val {
            BiKadane {
                fwd: KadaneMonoid::op(a.fwd, b.fwd),
                bwd: KadaneMonoid::op(b.bwd, a.bwd),
            }
        }
    }

    #[test]
    fn vertex_path_and_subtree_with_lazy_segtree() {
        let mut rng = StdRng::seed_from_u64(404);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let adj = random_tree(&mut rng, n);
            let root = rng.gen_range(0..n);
            let hld = Hld::new(&adj, root);

            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(-20..=20)).collect();
            let mut init = vec![SumVal::single(0); n];
            for u in 0..n {
                init[hld.pos(u)] = SumVal::single(brute[u]);
            }
            let mut seg = LazySegTree::<LazyAddSum<i64>>::from_slice(&init);

            for _ in 0..80 {
                match rng.gen_range(0..4) {
                    0 => {
                        let u = rng.gen_range(0..n);
                        let v = rng.gen_range(0..n);
                        let delta = rng.gen_range(-10..=10);
                        for x in path_nodes(&adj, u, v) {
                            brute[x] += delta;
                        }
                        for (l, r) in hld.path_ranges(u, v) {
                            seg.apply_range(l, r, delta);
                        }
                    }
                    1 => {
                        let u = rng.gen_range(0..n);
                        let delta = rng.gen_range(-10..=10);
                        for x in subtree_nodes(&adj, root, u) {
                            brute[x] += delta;
                        }
                        let (l, r) = hld.subtree_range(u);
                        seg.apply_range(l, r, delta);
                    }
                    2 => {
                        let u = rng.gen_range(0..n);
                        let v = rng.gen_range(0..n);
                        let want: i64 = path_nodes(&adj, u, v).iter().map(|&x| brute[x]).sum();
                        let got: i64 = hld
                            .path_ranges(u, v)
                            .into_iter()
                            .map(|(l, r)| seg.query(l, r).sum)
                            .sum();
                        assert_eq!(got, want);
                    }
                    _ => {
                        let u = rng.gen_range(0..n);
                        let want: i64 = subtree_nodes(&adj, root, u)
                            .iter()
                            .map(|&x| brute[x])
                            .sum();
                        let (l, r) = hld.subtree_range(u);
                        assert_eq!(seg.query(l, r).sum, want);
                    }
                }
            }
        }
    }

    #[test]
    fn non_commutative_ordered_path_with_segtree() {
        let mut rng = StdRng::seed_from_u64(405);
        for _ in 0..80 {
            let n = rng.gen_range(1..35);
            let adj = random_tree(&mut rng, n);
            let root = rng.gen_range(0..n);
            let hld = Hld::new(&adj, root);

            let mut brute: Vec<i64> = (0..n).map(|_| rng.gen_range(-30..=30)).collect();
            let mut init = vec![BiKadaneMonoid::id(); n];
            for u in 0..n {
                let kv = KadaneVal::single(brute[u]);
                init[hld.pos(u)] = BiKadane { fwd: kv, bwd: kv };
            }
            let mut seg = SegTree::<BiKadaneMonoid>::from_slice(&init);

            for _ in 0..60 {
                if rng.gen_bool(0.3) {
                    let u = rng.gen_range(0..n);
                    let val = rng.gen_range(-30..=30);
                    brute[u] = val;
                    let kv = KadaneVal::single(val);
                    seg.set(hld.pos(u), BiKadane { fwd: kv, bwd: kv });
                } else {
                    let u = rng.gen_range(0..n);
                    let v = rng.gen_range(0..n);
                    let (up, down) = hld.ordered_path_ranges(u, v);
                    let mut acc = KadaneMonoid::id();
                    for (l, r) in up {
                        acc = KadaneMonoid::op(acc, seg.query(l, r).bwd);
                    }
                    for (l, r) in down {
                        acc = KadaneMonoid::op(acc, seg.query(l, r).fwd);
                    }
                    let mut want = KadaneMonoid::id();
                    for x in path_nodes(&adj, u, v) {
                        want = KadaneMonoid::op(want, KadaneVal::single(brute[x]));
                    }
                    assert_eq!(acc, want);
                }
            }
        }
    }

    #[test]
    fn edge_weights_with_lazy_segtree() {
        let mut rng = StdRng::seed_from_u64(406);
        for _ in 0..80 {
            let n = rng.gen_range(2..35);
            let mut adj = vec![vec![]; n];
            let mut edges = Vec::new();
            for v in 1..n {
                let u = rng.gen_range(0..v);
                let w = rng.gen_range(-20..=20);
                adj[u].push(v);
                adj[v].push(u);
                edges.push((u, v, w));
            }
            let root = rng.gen_range(0..n);
            let hld = Hld::new(&adj, root);

            let mut edge_weight = vec![vec![0i64; n]; n];
            let mut init = vec![SumVal::single(0); n];
            for &(u, v, w) in &edges {
                edge_weight[u][v] = w;
                edge_weight[v][u] = w;
                init[hld.edge_pos(u, v)] = SumVal::single(w);
            }
            let mut seg = LazySegTree::<LazyAddSum<i64>>::from_slice(&init);

            for _ in 0..60 {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                if rng.gen_bool(0.4) {
                    let delta = rng.gen_range(-10..=10);
                    let p = path_nodes(&adj, u, v);
                    for w in p.windows(2) {
                        edge_weight[w[0]][w[1]] += delta;
                        edge_weight[w[1]][w[0]] += delta;
                    }
                    for (l, r) in hld.path_ranges_edges(u, v) {
                        seg.apply_range(l, r, delta);
                    }
                } else {
                    let p = path_nodes(&adj, u, v);
                    let want: i64 = p.windows(2).map(|w| edge_weight[w[0]][w[1]]).sum();
                    let got: i64 = hld
                        .path_ranges_edges(u, v)
                        .into_iter()
                        .map(|(l, r)| seg.query(l, r).sum)
                        .sum();
                    assert_eq!(got, want);
                }
            }
        }
    }
}
