use std::{
    cmp::Reverse,
    collections::{BinaryHeap, VecDeque},
};

#[derive(Clone, Copy)]
struct Edge {
    to: usize,
    rev: usize,
    cap: i64,
    cost: i64,
}

/// Minimum-cost maximum flow using Johnson potentials + Dijkstra.
/// 0-indexed directed graph; automatically runs SPFA once if any negative-cost edge was added.
/// Panics if a negative-cost cycle is reachable from `s`. Avoid cost*flow products exceeding `i64::MAX`.
pub struct MinCostMaxFlow {
    n: usize,
    adj: Vec<Vec<Edge>>,
    pot: Vec<i64>,
    has_neg: bool,
}

impl MinCostMaxFlow {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            adj: vec![vec![]; n],
            pot: vec![0; n],
            has_neg: false,
        }
    }

    pub fn add_edge(&mut self, u: usize, v: usize, cap: i64, cost: i64) {
        debug_assert!(cap >= 0, "edge capacity must be non-negative");
        if cost < 0 && cap > 0 {
            self.has_neg = true;
        }
        let a = self.adj[u].len();
        let b = if u == v { a + 1 } else { self.adj[v].len() };
        self.adj[u].push(Edge {
            to: v,
            rev: b,
            cap,
            cost,
        });
        self.adj[v].push(Edge {
            to: u,
            rev: a,
            cap: 0,
            cost: -cost,
        });
    }

    fn init_potentials_spfa(&mut self, s: usize) {
        const INF: i64 = i64::MAX / 4;
        let mut dist = vec![INF; self.n];
        let mut in_q = vec![false; self.n];
        let mut cnt = vec![0usize; self.n];
        let mut q = VecDeque::new();
        dist[s] = 0;
        in_q[s] = true;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            in_q[u] = false;
            for e in &self.adj[u] {
                if e.cap > 0 && dist[u] + e.cost < dist[e.to] {
                    dist[e.to] = dist[u] + e.cost;
                    if !in_q[e.to] {
                        cnt[e.to] += 1;
                        assert!(
                            cnt[e.to] < self.n,
                            "negative cost cycle reachable from source"
                        );
                        in_q[e.to] = true;
                        q.push_back(e.to);
                    }
                }
            }
        }
        for v in 0..self.n {
            self.pot[v] = if dist[v] < INF { dist[v] } else { 0 };
        }
        self.has_neg = false;
    }

    /// Pushes up to `max_flow_limit` (or maximum possible if `None`) from `s` to `t`,
    /// returning `(flow, cost)`. Mutates the residual graph.
    pub fn min_cost_max_flow(
        &mut self,
        s: usize,
        t: usize,
        max_flow_limit: Option<i64>,
    ) -> (i64, i64) {
        if s == t || max_flow_limit == Some(0) {
            return (0, 0);
        }
        if self.has_neg {
            self.init_potentials_spfa(s);
        }
        const INF: i64 = i64::MAX / 4;
        let mut total_flow = 0i64;
        let mut total_cost = 0i64;
        let mut dist = vec![INF; self.n];
        let mut parent = vec![(usize::MAX, 0usize); self.n];
        let mut pq = BinaryHeap::new();

        loop {
            if let Some(lim) = max_flow_limit {
                if total_flow >= lim {
                    break;
                }
            }
            dist.fill(INF);
            dist[s] = 0;
            pq.clear();
            pq.push(Reverse((0i64, s)));
            while let Some(Reverse((d, u))) = pq.pop() {
                if d > dist[u] {
                    continue;
                }
                for (i, e) in self.adj[u].iter().enumerate() {
                    if e.cap <= 0 {
                        continue;
                    }
                    let rc = e.cost + self.pot[u] - self.pot[e.to];
                    debug_assert!(rc >= 0, "negative reduced cost in Dijkstra");
                    let nd = d + rc;
                    if nd < dist[e.to] {
                        dist[e.to] = nd;
                        parent[e.to] = (u, i);
                        pq.push(Reverse((nd, e.to)));
                    }
                }
            }
            if dist[t] == INF {
                break;
            }
            for v in 0..self.n {
                if dist[v] < INF {
                    self.pot[v] += dist[v];
                }
            }

            let mut push = match max_flow_limit {
                Some(lim) => lim - total_flow,
                None => INF,
            };
            let mut v = t;
            while v != s {
                let (u, i) = parent[v];
                push = push.min(self.adj[u][i].cap);
                v = u;
            }
            let mut v = t;
            while v != s {
                let (u, i) = parent[v];
                let rev = self.adj[u][i].rev;
                self.adj[u][i].cap -= push;
                self.adj[v][rev].cap += push;
                v = u;
            }
            total_flow += push;
            total_cost += push * (self.pot[t] - self.pot[s]);
        }
        (total_flow, total_cost)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn spfa_mcmf(
        n: usize,
        edges: &[(usize, usize, i64, i64)],
        s: usize,
        t: usize,
        limit: Option<i64>,
    ) -> (i64, i64) {
        if s == t || limit == Some(0) {
            return (0, 0);
        }
        let mut adj = vec![vec![]; n];
        for &(u, v, cap, cost) in edges {
            let a = adj[u].len();
            let b = if u == v { a + 1 } else { adj[v].len() };
            adj[u].push((v, b, cap, cost));
            adj[v].push((u, a, 0, -cost));
        }
        const INF: i64 = i64::MAX / 4;
        let (mut flow, mut cost) = (0i64, 0i64);
        loop {
            if let Some(lim) = limit {
                if flow >= lim {
                    break;
                }
            }
            let mut dist = vec![INF; n];
            let mut par = vec![(usize::MAX, 0usize); n];
            let mut in_q = vec![false; n];
            let mut q = VecDeque::new();
            dist[s] = 0;
            in_q[s] = true;
            q.push_back(s);
            while let Some(u) = q.pop_front() {
                in_q[u] = false;
                for (i, &(v, _, cap, c)) in adj[u].iter().enumerate() {
                    if cap > 0 && dist[u] + c < dist[v] {
                        dist[v] = dist[u] + c;
                        par[v] = (u, i);
                        if !in_q[v] {
                            in_q[v] = true;
                            q.push_back(v);
                        }
                    }
                }
            }
            if dist[t] == INF {
                break;
            }
            let mut push = limit.map_or(INF, |lim| lim - flow);
            let mut v = t;
            while v != s {
                let (u, i) = par[v];
                push = push.min(adj[u][i].2);
                v = u;
            }
            let mut v = t;
            while v != s {
                let (u, i) = par[v];
                let rev = adj[u][i].1;
                adj[u][i].2 -= push;
                adj[v][rev].2 += push;
                v = u;
            }
            flow += push;
            cost += push * dist[t];
        }
        (flow, cost)
    }

    #[test]
    fn small_negative_edges_and_limit() {
        let mut g = MinCostMaxFlow::new(4);
        g.add_edge(0, 1, 2, 1);
        g.add_edge(0, 2, 2, 5);
        g.add_edge(1, 2, 1, -2);
        g.add_edge(1, 3, 1, 4);
        g.add_edge(2, 3, 2, 1);
        // Flow 1: 0->1->2->3 (cost 0), flow 1: 0->1->3 (cost 5) => (2, 5)
        assert_eq!(g.min_cost_max_flow(0, 3, Some(2)), (2, 5));
        // Remaining 1 unit via 0->2->3 (cost 6)
        assert_eq!(g.min_cost_max_flow(0, 3, None), (1, 6));
    }

    #[test]
    fn cyclic_non_negative_vs_spfa() {
        let mut rng = StdRng::seed_from_u64(404);
        for _ in 0..250 {
            let n = rng.gen_range(2..10);
            let m = rng.gen_range(0..28);
            let mut edges = Vec::with_capacity(m);
            let mut g = MinCostMaxFlow::new(n);
            for _ in 0..m {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..n);
                let cap = rng.gen_range(0..=8);
                let cost = rng.gen_range(0..=20);
                edges.push((u, v, cap, cost));
                g.add_edge(u, v, cap, cost);
            }
            let lim = if rng.gen_bool(0.5) {
                Some(rng.gen_range(0..=15))
            } else {
                None
            };
            assert_eq!(
                g.min_cost_max_flow(0, n - 1, lim),
                spfa_mcmf(n, &edges, 0, n - 1, lim)
            );
        }
    }

    #[test]
    fn random_dag_with_negative_costs_vs_spfa() {
        let mut rng = StdRng::seed_from_u64(77);
        for _ in 0..300 {
            let n = rng.gen_range(2..10);
            let m = rng.gen_range(0..25);
            let mut edges = Vec::with_capacity(m);
            let mut g = MinCostMaxFlow::new(n);
            for _ in 0..m {
                let u = rng.gen_range(0..n - 1);
                let v = rng.gen_range(u + 1..n);
                let cap = rng.gen_range(0..=8);
                let cost = rng.gen_range(-10..=15);
                edges.push((u, v, cap, cost));
                g.add_edge(u, v, cap, cost);
            }
            let lim = if rng.gen_bool(0.5) {
                Some(rng.gen_range(0..=12))
            } else {
                None
            };
            assert_eq!(
                g.min_cost_max_flow(0, n - 1, lim),
                spfa_mcmf(n, &edges, 0, n - 1, lim)
            );
        }
    }
}
