use std::collections::VecDeque;

/// Functional graph decomposition (each vertex has out-degree 1: `u -> next[u]`, 0-indexed).
/// Each weakly connected component is a single directed cycle with trees feeding into it.
/// `cycle_pos[u]` is the 0-based index on its cycle if `in_cycle[u]`, else `usize::MAX`.
/// Build: O(V log V), `kth_successor`: O(log V) (or O(1) once on cycle).
pub struct FunctionalGraph {
    pub n: usize,
    pub next: Vec<usize>,
    pub comp: Vec<usize>,
    pub in_cycle: Vec<bool>,
    pub cycle_id: Vec<usize>,
    pub cycle_pos: Vec<usize>,
    pub cycle_len: Vec<usize>,
    pub cycles: Vec<Vec<usize>>,
    pub dist_to_cycle: Vec<usize>,
    pub cycle_entry: Vec<usize>,
    up: Vec<Vec<usize>>,
}

impl FunctionalGraph {
    pub fn new(next: &[usize]) -> Self {
        let n = next.len();
        let mut in_deg = vec![0usize; n];
        for &v in next {
            in_deg[v] += 1;
        }
        let mut q = VecDeque::new();
        for (u, &d) in in_deg.iter().enumerate() {
            if d == 0 {
                q.push_back(u);
            }
        }
        let mut order = Vec::new();
        while let Some(u) = q.pop_front() {
            order.push(u);
            let v = next[u];
            in_deg[v] -= 1;
            if in_deg[v] == 0 {
                q.push_back(v);
            }
        }

        let in_cycle: Vec<bool> = in_deg.iter().map(|&d| d > 0).collect();
        let mut comp = vec![usize::MAX; n];
        let mut cycle_id = vec![usize::MAX; n];
        let mut cycle_pos = vec![usize::MAX; n];
        let mut dist_to_cycle = vec![0usize; n];
        let mut cycle_entry = vec![usize::MAX; n];
        let mut cycle_len = Vec::new();
        let mut cycles = Vec::new();

        for s in 0..n {
            if !in_cycle[s] || cycle_id[s] != usize::MAX {
                continue;
            }
            let cid = cycles.len();
            let mut cyc = Vec::new();
            let mut cur = s;
            loop {
                cycle_id[cur] = cid;
                comp[cur] = cid;
                cycle_pos[cur] = cyc.len();
                cycle_entry[cur] = cur;
                cyc.push(cur);
                cur = next[cur];
                if cur == s {
                    break;
                }
            }
            cycle_len.push(cyc.len());
            cycles.push(cyc);
        }

        for &u in order.iter().rev() {
            let v = next[u];
            comp[u] = comp[v];
            cycle_id[u] = cycle_id[v];
            dist_to_cycle[u] = dist_to_cycle[v] + 1;
            cycle_entry[u] = cycle_entry[v];
        }

        let levels = if n <= 1 { 1 } else { (n.ilog2() as usize) + 1 };
        let mut up = vec![next.to_vec()];
        for lv in 1..levels {
            let prev = &up[lv - 1];
            let cur: Vec<usize> = (0..n).map(|u| prev[prev[u]]).collect();
            up.push(cur);
        }

        Self {
            n,
            next: next.to_vec(),
            comp,
            in_cycle,
            cycle_id,
            cycle_pos,
            cycle_len,
            cycles,
            dist_to_cycle,
            cycle_entry,
            up,
        }
    }

    /// Returns the vertex reached after taking `k` steps from `u` (`k = 0` returns `u`).
    pub fn kth_successor(&self, mut u: usize, k: u64) -> usize {
        let d = self.dist_to_cycle[u] as u64;
        if k <= d {
            for (lv, row) in self.up.iter().enumerate() {
                if (k >> lv) & 1 == 1 {
                    u = row[u];
                }
            }
            return u;
        }
        let cid = self.cycle_id[u];
        let len = self.cycle_len[cid];
        let entry = self.cycle_entry[u];
        let rem = (k - d) % (len as u64);
        let pos = (self.cycle_pos[entry] + rem as usize) % len;
        self.cycles[cid][pos]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small_and_large_k() {
        // 0 -> 1 -> 2 -> 1, 3 -> 3, 4 -> 0
        let fg = FunctionalGraph::new(&[1, 2, 1, 3, 0]);
        assert_eq!(fg.in_cycle, vec![false, true, true, true, false]);
        assert_eq!(fg.dist_to_cycle, vec![1, 0, 0, 0, 2]);
        assert_eq!(fg.cycle_entry, vec![1, 1, 2, 3, 1]);
        assert_eq!(fg.cycle_pos[4], usize::MAX);
        assert_eq!(fg.kth_successor(4, 0), 4);
        assert_eq!(fg.kth_successor(4, 1), 0);
        assert_eq!(fg.kth_successor(4, 2), 1);
        assert_eq!(fg.kth_successor(4, 3), 2);
        assert_eq!(fg.kth_successor(4, 1_000_000_000_000_000_001), 2);
        assert_eq!(fg.kth_successor(3, u64::MAX), 3);
    }

    #[test]
    fn random_vs_simulation() {
        let mut rng = StdRng::seed_from_u64(107);
        for _ in 0..300 {
            let n = rng.gen_range(1..25);
            let next: Vec<usize> = (0..n).map(|_| rng.gen_range(0..n)).collect();
            let fg = FunctionalGraph::new(&next);
            for u in 0..n {
                let mut cur = u;
                for k in 0..=2 * n {
                    assert_eq!(fg.kth_successor(u, k as u64), cur);
                    cur = next[cur];
                }
                let big_k = rng.gen_range(0..10_000u64) + 1_000_000_000_000u64;
                // Step to cycle then reduce mod cycle_len
                let mut v = u;
                let mut vis = vec![usize::MAX; n];
                let mut step = 0usize;
                while vis[v] == usize::MAX {
                    vis[v] = step;
                    v = next[v];
                    step += 1;
                }
                let tail = vis[v];
                let clen = step - tail;
                assert_eq!(fg.dist_to_cycle[u], tail);
                assert_eq!(fg.cycle_entry[u], v);
                assert_eq!(fg.cycle_len[fg.cycle_id[u]], clen);
                assert_eq!(fg.in_cycle[u], tail == 0);
                let rem = tail as u64 + (big_k - tail as u64) % (clen as u64);
                let mut exp = u;
                for _ in 0..rem {
                    exp = next[exp];
                }
                assert_eq!(fg.kth_successor(u, big_k), exp);
            }
        }
    }
}
