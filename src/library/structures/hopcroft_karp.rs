use std::collections::VecDeque;

/// Maximum bipartite matching (Hopcroft-Karp), 0-indexed with left `0..n` and right `0..m`.
/// `compute()` returns `(matching_size, btoa)` where `btoa[b]` is left mate or `-1`. O(E sqrt(V)).
#[allow(non_snake_case)]
pub struct HopcroftKarp {
    n: usize,
    m: usize,
    adj: Vec<Vec<usize>>,
    A: Vec<i32>,
    B: Vec<i32>,
}

impl HopcroftKarp {
    pub fn new(n: usize, m: usize) -> Self {
        Self {
            n,
            m,
            adj: vec![vec![]; n],
            A: vec![0; n],
            B: vec![0; m],
        }
    }

    pub fn add_left(&mut self, u: usize, v: usize) {
        self.adj[u].push(v);
    }

    pub fn modify_m(&mut self, m: usize) {
        self.m = m;
    }

    pub fn compute(&mut self) -> (usize, Vec<i32>) {
        let mut res = 0;
        let mut cur = vec![];
        let mut next = vec![];
        let mut btoa = vec![-1; self.m];

        loop {
            self.A.iter_mut().for_each(|x| *x = 0);
            self.B.iter_mut().for_each(|x| *x = 0);
            cur.clear();
            for i in 0..self.m {
                if btoa[i] != -1 {
                    self.A[btoa[i] as usize] = -1;
                }
            }

            for i in 0..self.n {
                if self.A[i] == 0 {
                    cur.push(i);
                }
            }

            for lay in 1.. {
                let mut islast = false;
                next.clear();
                for i in 0..cur.len() {
                    let a = cur[i];
                    for j in 0..self.adj[a].len() {
                        let b = self.adj[a][j];
                        if b >= self.m {
                            continue;
                        }
                        if btoa[b] == -1 {
                            self.B[b] = lay;
                            islast = true;
                        } else if btoa[b] != a as i32 && self.B[b] == 0 {
                            self.B[b] = lay;
                            next.push(btoa[b] as usize);
                        }
                    }
                }
                if islast {
                    break;
                }
                if next.len() == 0 {
                    return (res, btoa);
                }
                for i in 0..next.len() {
                    self.A[next[i] as usize] = lay;
                }
                std::mem::swap(&mut cur, &mut next);
            }

            for i in 0..self.n {
                res += self.dfs(i, 0, &mut btoa);
            }
        }
    }

    fn dfs(&mut self, a: usize, l: i32, btoa: &mut Vec<i32>) -> usize {
        if self.A[a] != l {
            return 0;
        }
        self.A[a] = -1;
        for i in 0..self.adj[a].len() {
            let b = self.adj[a][i];
            if b >= self.m {
                continue;
            }
            if self.B[b] == l + 1 {
                self.B[b] = 0;
                if btoa[b] == -1 || self.dfs(btoa[b] as usize, l + 1, btoa) != 0 {
                    btoa[b] = a as i32;
                    return 1;
                }
            }
        }
        return 0;
    }

    fn konig_reach(&mut self) -> (Vec<bool>, Vec<bool>) {
        let (_, btoa) = self.compute();
        let mut matched_l = vec![false; self.n];
        for b in 0..self.m {
            if btoa[b] != -1 {
                matched_l[btoa[b] as usize] = true;
            }
        }
        let mut vis_l = vec![false; self.n];
        let mut vis_r = vec![false; self.m];
        let mut q = VecDeque::new();
        for a in 0..self.n {
            if !matched_l[a] {
                vis_l[a] = true;
                q.push_back(a);
            }
        }
        while let Some(a) = q.pop_front() {
            for &b in &self.adj[a] {
                if b >= self.m || vis_r[b] {
                    continue;
                }
                if btoa[b] != a as i32 {
                    vis_r[b] = true;
                    if btoa[b] != -1 {
                        let na = btoa[b] as usize;
                        if !vis_l[na] {
                            vis_l[na] = true;
                            q.push_back(na);
                        }
                    }
                }
            }
        }
        (vis_l, vis_r)
    }

    /// Minimum vertex cover `(left_vertices, right_vertices)` via König's theorem.
    pub fn min_vertex_cover(&mut self) -> (Vec<usize>, Vec<usize>) {
        let (vis_l, vis_r) = self.konig_reach();
        let left = (0..self.n).filter(|&a| !vis_l[a]).collect();
        let right = (0..self.m).filter(|&b| vis_r[b]).collect();
        (left, right)
    }

    /// Maximum independent set `(left_vertices, right_vertices)` via König's theorem.
    pub fn max_independent_set(&mut self) -> (Vec<usize>, Vec<usize>) {
        let (vis_l, vis_r) = self.konig_reach();
        let left = (0..self.n).filter(|&a| vis_l[a]).collect();
        let right = (0..self.m).filter(|&b| !vis_r[b]).collect();
        (left, right)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn augmenting_path_len3_and_konig() {
        // Forces length-3 augmenting path: L0-R0, L1-R0, L0-R1
        let mut hk = HopcroftKarp::new(2, 2);
        hk.add_left(0, 0);
        hk.add_left(0, 1);
        hk.add_left(1, 0);
        let (sz, _) = hk.compute();
        assert_eq!(sz, 2);
        let (mvc_l, mvc_r) = hk.min_vertex_cover();
        assert_eq!(mvc_l.len() + mvc_r.len(), 2);
        let (mis_l, mis_r) = hk.max_independent_set();
        assert_eq!(mis_l.len() + mis_r.len(), 2);
    }

    #[test]
    fn random_mvc_and_mis() {
        let mut rng = StdRng::seed_from_u64(888);
        for _ in 0..300 {
            let n = rng.gen_range(0..=15);
            let m = rng.gen_range(0..=15);
            let e_cnt = if n == 0 || m == 0 {
                0
            } else {
                rng.gen_range(0..=n * m)
            };
            let mut hk = HopcroftKarp::new(n, m);
            let mut edges = Vec::with_capacity(e_cnt);
            for _ in 0..e_cnt {
                let u = rng.gen_range(0..n);
                let v = rng.gen_range(0..m);
                hk.add_left(u, v);
                edges.push((u, v));
            }
            // Also include an edge >= m when testing modify_m
            if n > 0 {
                hk.add_left(0, m + 1);
            }
            let (match_sz, btoa) = hk.compute();
            let mut seen_l = vec![false; n];
            let mut cnt = 0;
            for b in 0..m {
                if btoa[b] != -1 {
                    let a = btoa[b] as usize;
                    assert!(!seen_l[a]);
                    seen_l[a] = true;
                    assert!(edges.contains(&(a, b)));
                    cnt += 1;
                }
            }
            assert_eq!(cnt, match_sz);

            let (mvc_l, mvc_r) = hk.min_vertex_cover();
            assert_eq!(mvc_l.len() + mvc_r.len(), match_sz);
            let mut in_mvc_l = vec![false; n];
            let mut in_mvc_r = vec![false; m];
            for &a in &mvc_l {
                in_mvc_l[a] = true;
            }
            for &b in &mvc_r {
                in_mvc_r[b] = true;
            }
            for &(u, v) in &edges {
                assert!(in_mvc_l[u] || in_mvc_r[v]);
            }

            let (mis_l, mis_r) = hk.max_independent_set();
            assert_eq!(mis_l.len() + mis_r.len(), n + m - match_sz);
            let mut in_mis_l = vec![false; n];
            let mut in_mis_r = vec![false; m];
            for &a in &mis_l {
                in_mis_l[a] = true;
            }
            for &b in &mis_r {
                in_mis_r[b] = true;
            }
            for &(u, v) in &edges {
                assert!(!(in_mis_l[u] && in_mis_r[v]));
            }
        }
    }
}
