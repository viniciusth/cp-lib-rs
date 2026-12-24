use std::collections::VecDeque;

#[derive(Clone, Copy)]
struct Edge {
    to: usize,
    rev: usize,
    cap: i64,
    init_cap: i64,
}

/// Maximum flow / minimum s-t cut (Dinic's algorithm with capacity scaling).
/// 0-indexed directed graph; for undirected edges add both `(u, v, cap)` and `(v, u, cap)`.
/// Avoid capacity sums exceeding `i64::MAX`.
pub struct Dinic {
    n: usize,
    adj: Vec<Vec<Edge>>,
    edges_pos: Vec<(usize, usize)>,
    level: Vec<usize>,
    ptr: Vec<usize>,
}

impl Dinic {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            adj: vec![vec![]; n],
            edges_pos: Vec::new(),
            level: vec![0; n],
            ptr: vec![0; n],
        }
    }

    /// Adds a directed edge `u -> v` with capacity `cap` and returns its edge index.
    pub fn add_edge(&mut self, u: usize, v: usize, cap: i64) -> usize {
        debug_assert!(cap >= 0, "edge capacity must be non-negative");
        let a = self.adj[u].len();
        let b = if u == v { a + 1 } else { self.adj[v].len() };
        self.adj[u].push(Edge {
            to: v,
            rev: b,
            cap,
            init_cap: cap,
        });
        self.adj[v].push(Edge {
            to: u,
            rev: a,
            cap: 0,
            init_cap: 0,
        });
        self.edges_pos.push((u, a));
        self.edges_pos.len() - 1
    }

    /// Computes maximum `s -> t` flow (incremental if called multiple times without `reset_flow`).
    pub fn max_flow(&mut self, s: usize, t: usize) -> i64 {
        if s == t {
            return 0;
        }
        let max_cap = self.adj.iter().flatten().map(|e| e.cap).max().unwrap_or(0);
        if max_cap <= 0 {
            return 0;
        }
        let mut lim = 1i64 << (63 - max_cap.leading_zeros());
        let mut total_flow = 0i64;
        while lim > 0 {
            while self.bfs(s, t, lim) {
                self.ptr.fill(0);
                total_flow += self.dfs(s, t, i64::MAX, lim);
            }
            lim >>= 1;
        }
        total_flow
    }

    fn bfs(&mut self, s: usize, t: usize, lim: i64) -> bool {
        self.level.fill(usize::MAX);
        self.level[s] = 0;
        let mut q = VecDeque::new();
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            if u == t {
                return true;
            }
            let next_lvl = self.level[u] + 1;
            for e in &self.adj[u] {
                if e.cap >= lim && self.level[e.to] == usize::MAX {
                    self.level[e.to] = next_lvl;
                    q.push_back(e.to);
                }
            }
        }
        self.level[t] != usize::MAX
    }

    fn dfs(&mut self, u: usize, t: usize, mut pushed: i64, lim: i64) -> i64 {
        if u == t {
            return pushed;
        }
        let mut total = 0i64;
        let next_lvl = self.level[u] + 1;
        while self.ptr[u] < self.adj[u].len() {
            let i = self.ptr[u];
            let e = self.adj[u][i];
            if e.cap >= lim && self.level[e.to] == next_lvl {
                let tr = self.dfs(e.to, t, pushed.min(e.cap), lim);
                if tr > 0 {
                    self.adj[u][i].cap -= tr;
                    self.adj[e.to][e.rev].cap += tr;
                    total += tr;
                    pushed -= tr;
                    if pushed < lim {
                        break;
                    }
                }
            }
            self.ptr[u] += 1;
        }
        total
    }

    /// Returns `s`'s side of the minimum cut (`true` iff reachable from `s` in residual graph).
    /// Call after `max_flow(s, t)`.
    pub fn min_cut(&self, s: usize) -> Vec<bool> {
        let mut vis = vec![false; self.n];
        let mut q = VecDeque::new();
        vis[s] = true;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            for e in &self.adj[u] {
                if e.cap > 0 && !vis[e.to] {
                    vis[e.to] = true;
                    q.push_back(e.to);
                }
            }
        }
        vis
    }

    /// Net flow pushed along the edge returned by `add_edge` at index `idx`.
    pub fn edge_flow(&self, idx: usize) -> i64 {
        let (u, i) = self.edges_pos[idx];
        let e = &self.adj[u][i];
        e.init_cap - e.cap
    }

    /// Resets all edge flows to 0 while keeping the graph structure intact.
    pub fn reset_flow(&mut self) {
        for list in &mut self.adj {
            for e in list {
                e.cap = e.init_cap;
            }
        }
    }

    fn zero_edge(&mut self, idx: usize) {
        let (u, i) = self.edges_pos[idx];
        let (v, rev) = (self.adj[u][i].to, self.adj[u][i].rev);
        self.adj[u][i].cap = 0;
        self.adj[v][rev].cap = 0;
    }
}

/// Lower-bounded feasible `s -> t` maximum flow (and circulation) built on `Dinic`.
/// 0-indexed directed graph with edge flow bounds `0 <= lo <= hi`; assumes non-negative net `s -> t` flow.
pub struct DemandsFlow {
    n: usize,
    edges: Vec<(usize, usize, i64, i64)>,
    infeasible: bool,
    dinic: Option<Dinic>,
    dinic_edges: Vec<usize>,
}

impl DemandsFlow {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            edges: Vec::new(),
            infeasible: false,
            dinic: None,
            dinic_edges: Vec::new(),
        }
    }

    /// Adds a directed edge `u -> v` requiring flow in `[lo, hi]` and returns its edge index.
    pub fn add_edge(&mut self, u: usize, v: usize, lo: i64, hi: i64) -> usize {
        debug_assert!(lo >= 0, "lower bound must be non-negative");
        if lo > hi {
            self.infeasible = true;
        }
        self.edges.push((u, v, lo, hi));
        self.edges.len() - 1
    }

    /// Returns `Some(max_flow)` if a feasible `s -> t` flow exists, or `None` otherwise.
    /// Pass `s == t` to check circulation feasibility (`Some(0)` if feasible).
    pub fn solve_max_flow(&mut self, s: usize, t: usize) -> Option<i64> {
        if self.infeasible {
            return None;
        }
        let ss = self.n;
        let tt = self.n + 1;
        let mut dinic = Dinic::new(self.n + 2);
        let mut balance = vec![0i64; self.n];
        let mut dinic_edges = Vec::with_capacity(self.edges.len());

        for &(u, v, lo, hi) in &self.edges {
            dinic_edges.push(dinic.add_edge(u, v, hi - lo));
            balance[u] -= lo;
            balance[v] += lo;
        }

        let mut total_demand = 0i64;
        for v in 0..self.n {
            if balance[v] > 0 {
                dinic.add_edge(ss, v, balance[v]);
                total_demand += balance[v];
            } else if balance[v] < 0 {
                dinic.add_edge(v, tt, -balance[v]);
            }
        }

        if s == t {
            if dinic.max_flow(ss, tt) != total_demand {
                return None;
            }
            self.dinic_edges = dinic_edges;
            self.dinic = Some(dinic);
            return Some(0);
        }

        let back_idx = dinic.add_edge(t, s, i64::MAX / 2);
        if dinic.max_flow(ss, tt) != total_demand {
            return None;
        }
        let base_flow = dinic.edge_flow(back_idx);
        dinic.zero_edge(back_idx);
        let extra = dinic.max_flow(s, t);
        self.dinic_edges = dinic_edges;
        self.dinic = Some(dinic);
        Some(base_flow + extra)
    }

    /// Flow pushed along edge `idx` in the last `Some` result of `solve_max_flow`.
    pub fn edge_flow(&self, idx: usize) -> i64 {
        let dinic = self
            .dinic
            .as_ref()
            .expect("solve_max_flow must succeed first");
        self.edges[idx].2 + dinic.edge_flow(self.dinic_edges[idx])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn edmonds_karp(n: usize, edges: &[(usize, usize, i64)], s: usize, t: usize) -> i64 {
        if s == t {
            return 0;
        }
        let mut cap = vec![vec![0i64; n]; n];
        for &(u, v, c) in edges {
            cap[u][v] += c;
        }
        let mut flow = 0i64;
        loop {
            let mut par = vec![usize::MAX; n];
            par[s] = s;
            let mut q = VecDeque::new();
            q.push_back(s);
            while let Some(u) = q.pop_front() {
                if u == t {
                    break;
                }
                for v in 0..n {
                    if par[v] == usize::MAX && cap[u][v] > 0 {
                        par[v] = u;
                        q.push_back(v);
                    }
                }
            }
            if par[t] == usize::MAX {
                break;
            }
            let mut push = i64::MAX;
            let mut v = t;
            while v != s {
                let u = par[v];
                push = push.min(cap[u][v]);
                v = u;
            }
            v = t;
            while v != s {
                let u = par[v];
                cap[u][v] -= push;
                cap[v][u] += push;
                v = u;
            }
            flow += push;
        }
        flow
    }

    #[test]
    fn dinic_classic_and_min_cut() {
        let mut d = Dinic::new(6);
        let edges = vec![
            (0, 1, 16),
            (0, 2, 13),
            (1, 2, 10),
            (2, 1, 4),
            (1, 3, 12),
            (3, 2, 9),
            (2, 4, 14),
            (4, 3, 7),
            (3, 5, 20),
            (4, 5, 4),
        ];
        let idxs: Vec<_> = edges.iter().map(|&(u, v, c)| d.add_edge(u, v, c)).collect();
        let f = d.max_flow(0, 5);
        assert_eq!(f, 23);

        let cut = d.min_cut(0);
        assert!(cut[0] && !cut[5]);
        let cut_cap: i64 = edges
            .iter()
            .filter(|&&(u, v, _)| cut[u] && !cut[v])
            .map(|&(_, _, c)| c)
            .sum();
        assert_eq!(cut_cap, f);

        let mut net = vec![0i64; 6];
        for (i, &(u, v, c)) in edges.iter().enumerate() {
            let ef = d.edge_flow(idxs[i]);
            assert!(0 <= ef && ef <= c);
            net[u] -= ef;
            net[v] += ef;
        }
        assert_eq!(net[0], -f);
        assert_eq!(net[5], f);
        for v in 1..5 {
            assert_eq!(net[v], 0);
        }

        d.reset_flow();
        assert_eq!(d.max_flow(0, 5), 23);
    }

    #[test]
    fn dinic_random_vs_edmonds_karp() {
        let mut rng = StdRng::seed_from_u64(42);
        for _ in 0..300 {
            let n = rng.gen_range(2..12);
            let m = rng.gen_range(0..35);
            let mut edges = Vec::with_capacity(m);
            let mut dinic = Dinic::new(n);
            let mut idxs = Vec::with_capacity(m);
            for _ in 0..m {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                let cap = if rng.gen_bool(0.2) {
                    rng.gen_range(0..=1_000_000_000_000i64)
                } else {
                    rng.gen_range(0..=20i64)
                };
                edges.push((u, v, cap));
                idxs.push(dinic.add_edge(u, v, cap));
            }
            let s = rng.gen_range(0..n);
            let t = rng.gen_range(0..n);
            let got = dinic.max_flow(s, t);
            let expected = edmonds_karp(n, &edges, s, t);
            assert_eq!(got, expected);

            if s != t {
                let cut = dinic.min_cut(s);
                assert!(cut[s] && !cut[t]);
                let cut_cap: i64 = edges
                    .iter()
                    .filter(|&&(u, v, _)| cut[u] && !cut[v])
                    .map(|&(_, _, c)| c)
                    .sum();
                assert_eq!(cut_cap, got);
            }

            let mut net = vec![0i64; n];
            for (i, &(u, v, c)) in edges.iter().enumerate() {
                let ef = dinic.edge_flow(idxs[i]);
                assert!(0 <= ef && ef <= c);
                net[u] -= ef;
                net[v] += ef;
            }
            if s != t {
                assert_eq!(net[s], -got);
                assert_eq!(net[t], got);
            }
            for v in 0..n {
                if v != s && v != t {
                    assert_eq!(net[v], 0);
                }
            }
        }
    }

    #[test]
    fn demands_flow_cases_and_stress() {
        // Feasible case with forced lower bound cycle and s -> t push
        let mut df = DemandsFlow::new(4);
        df.add_edge(0, 1, 2, 5);
        df.add_edge(1, 2, 2, 4);
        df.add_edge(2, 3, 1, 5);
        df.add_edge(0, 3, 0, 2);
        assert_eq!(df.solve_max_flow(0, 3), Some(6));

        // Infeasible lower bounds
        let mut df_bad = DemandsFlow::new(3);
        df_bad.add_edge(0, 1, 4, 5);
        df_bad.add_edge(1, 2, 1, 3);
        assert_eq!(df_bad.solve_max_flow(0, 2), None);

        // Circulation check (s == t)
        let mut circ = DemandsFlow::new(3);
        circ.add_edge(0, 1, 2, 3);
        circ.add_edge(1, 2, 2, 3);
        circ.add_edge(2, 0, 2, 3);
        assert_eq!(circ.solve_max_flow(0, 0), Some(0));

        // Random stress test against brute-force DFS over small integer capacities
        let mut rng = StdRng::seed_from_u64(1337);
        for _ in 0..200 {
            let n = rng.gen_range(2..=5);
            let m = rng.gen_range(1..=7);
            let mut edges = Vec::with_capacity(m);
            let mut df = DemandsFlow::new(n);
            for _ in 0..m {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                let lo = rng.gen_range(0..=3i64);
                let hi = lo + rng.gen_range(0..=3i64);
                edges.push((u, v, lo, hi));
                df.add_edge(u, v, lo, hi);
            }
            let s = 0;
            let t = n - 1;
            let got = df.solve_max_flow(s, t);

            // Brute-force all edge flow assignments
            let mut cur = vec![0i64; m];
            let mut best: Option<i64> = None;
            fn dfs_bf(
                idx: usize,
                n: usize,
                s: usize,
                t: usize,
                edges: &[(usize, usize, i64, i64)],
                cur: &mut [i64],
                best: &mut Option<i64>,
            ) {
                if idx == edges.len() {
                    let mut net = vec![0i64; n];
                    for (i, &(u, v, _, _)) in edges.iter().enumerate() {
                        net[u] -= cur[i];
                        net[v] += cur[i];
                    }
                    for v in 0..n {
                        if v != s && v != t && net[v] != 0 {
                            return;
                        }
                    }
                    let flow = net[t];
                    if flow >= 0 {
                        *best = Some(best.map_or(flow, |b| b.max(flow)));
                    }
                    return;
                }
                let (_, _, lo, hi) = edges[idx];
                for f in lo..=hi {
                    cur[idx] = f;
                    dfs_bf(idx + 1, n, s, t, edges, cur, best);
                }
            }
            dfs_bf(0, n, s, t, &edges, &mut cur, &mut best);
            assert_eq!(got, best);
            if let Some(f) = got {
                let mut net = vec![0i64; n];
                for (i, &(u, v, lo, hi)) in edges.iter().enumerate() {
                    let ef = df.edge_flow(i);
                    assert!(lo <= ef && ef <= hi);
                    net[u] -= ef;
                    net[v] += ef;
                }
                assert_eq!(net[s], -f);
                assert_eq!(net[t], f);
                for v in 0..n {
                    if v != s && v != t {
                        assert_eq!(net[v], 0);
                    }
                }
            }
        }
    }
}
