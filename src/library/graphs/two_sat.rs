use crate::library::graphs::scc::scc;

/// 2-SAT solver using Tarjan's SCC (`O(V + E)`).
/// Variables are 0-indexed (`0..n`). Literals are `(var, val)` where `val == true` means `var`
/// and `val == false` means `!var`. `add_at_most_one` adds `k - 1` auxiliary variables internally.
pub struct TwoSat {
    n_orig: usize,
    adj: Vec<Vec<usize>>,
}

impl TwoSat {
    pub fn new(n: usize) -> Self {
        Self {
            n_orig: n,
            adj: vec![vec![]; 2 * n],
        }
    }

    fn lit(x: usize, val: bool) -> usize {
        2 * x + (!val as usize)
    }

    fn add_var(&mut self) -> usize {
        let id = self.adj.len() / 2;
        self.adj.push(vec![]);
        self.adj.push(vec![]);
        id
    }

    /// Adds clause `(x == val_x) || (y == val_y)`.
    pub fn add_clause(&mut self, x: usize, val_x: bool, y: usize, val_y: bool) {
        let a = Self::lit(x, val_x);
        let b = Self::lit(y, val_y);
        self.adj[a ^ 1].push(b);
        self.adj[b ^ 1].push(a);
    }

    /// Alias for [`Self::add_clause`]: `(x == val_x) || (y == val_y)`.
    pub fn add_or(&mut self, x: usize, val_x: bool, y: usize, val_y: bool) {
        self.add_clause(x, val_x, y, val_y);
    }

    /// Forces `x == val`.
    pub fn set_val(&mut self, x: usize, val: bool) {
        self.add_clause(x, val, x, val);
    }

    /// Adds implication `(x == val_x) => (y == val_y)`.
    pub fn add_implies(&mut self, x: usize, val_x: bool, y: usize, val_y: bool) {
        self.add_clause(x, !val_x, y, val_y);
    }

    /// Adds constraint `(x == val_x) ^ (y == val_y)`.
    pub fn add_xor(&mut self, x: usize, val_x: bool, y: usize, val_y: bool) {
        self.add_clause(x, val_x, y, val_y);
        self.add_clause(x, !val_x, y, !val_y);
    }

    /// Constrains at most one literal in `lits` to hold, using O(k) prefix auxiliary variables.
    pub fn add_at_most_one(&mut self, lits: &[(usize, bool)]) {
        if lits.len() <= 1 {
            return;
        }
        let k = lits.len();
        let p0 = self.add_var();
        let mut prev = p0;
        self.add_implies(lits[0].0, lits[0].1, prev, true);
        for i in 1..k - 1 {
            self.add_implies(lits[i].0, lits[i].1, prev, false);
            let cur = self.add_var();
            self.add_implies(prev, true, cur, true);
            self.add_implies(lits[i].0, lits[i].1, cur, true);
            prev = cur;
        }
        self.add_implies(lits[k - 1].0, lits[k - 1].1, prev, false);
    }

    /// Returns a satisfying assignment for the original `n` variables, or `None` if unsatisfiable.
    pub fn solve(&self) -> Option<Vec<bool>> {
        let total = self.adj.len() / 2;
        let (_, comp) = scc(&self.adj);
        for i in 0..total {
            if comp[2 * i] == comp[2 * i + 1] {
                return None;
            }
        }
        Some(
            (0..self.n_orig)
                .map(|i| comp[2 * i] > comp[2 * i + 1])
                .collect(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small_sat_and_unsat() {
        let mut ts = TwoSat::new(3);
        ts.add_or(0, true, 1, true);
        ts.add_xor(1, true, 2, true);
        ts.set_val(0, false);
        let ans = ts.solve().unwrap();
        assert_eq!(ans, vec![false, true, false]);

        let mut bad = TwoSat::new(2);
        bad.add_xor(0, true, 1, true);
        bad.add_implies(0, true, 1, true);
        bad.add_implies(1, true, 0, true);
        assert_eq!(bad.solve(), None);
    }

    #[test]
    fn at_most_one_edge_cases() {
        let mut ts = TwoSat::new(4);
        ts.add_at_most_one(&[]);
        ts.add_at_most_one(&[(0, true)]);
        ts.add_at_most_one(&[(0, true), (1, true), (2, false), (3, true)]);
        ts.set_val(0, true);
        let ans = ts.solve().unwrap();
        assert!(ans[0]);
        assert!(!ans[1]);
        assert!(ans[2]);
        assert!(!ans[3]);

        ts.set_val(3, true);
        assert_eq!(ts.solve(), None);
    }

    #[test]
    fn random_vs_bruteforce() {
        let mut rng = StdRng::seed_from_u64(104);
        for _ in 0..400 {
            let n = rng.gen_range(1..9);
            let mut ts = TwoSat::new(n);
            let mut checks: Vec<Box<dyn Fn(&[bool]) -> bool>> = Vec::new();
            let c_cnt = rng.gen_range(0..15);
            for _ in 0..c_cnt {
                match rng.gen_range(0..5) {
                    0 => {
                        let (x, vx) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        let (y, vy) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        ts.add_clause(x, vx, y, vy);
                        checks.push(Box::new(move |a| a[x] == vx || a[y] == vy));
                    }
                    1 => {
                        let (x, vx) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        ts.set_val(x, vx);
                        checks.push(Box::new(move |a| a[x] == vx));
                    }
                    2 => {
                        let (x, vx) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        let (y, vy) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        ts.add_implies(x, vx, y, vy);
                        checks.push(Box::new(move |a| a[x] != vx || a[y] == vy));
                    }
                    3 => {
                        let (x, vx) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        let (y, vy) = (rng.gen_range(0..n), rng.gen_bool(0.5));
                        ts.add_xor(x, vx, y, vy);
                        checks.push(Box::new(move |a| (a[x] == vx) ^ (a[y] == vy)));
                    }
                    _ => {
                        let k = rng.gen_range(0..=n.min(5));
                        let lits: Vec<_> = (0..k)
                            .map(|_| (rng.gen_range(0..n), rng.gen_bool(0.5)))
                            .collect();
                        ts.add_at_most_one(&lits);
                        checks.push(Box::new(move |a| {
                            lits.iter().filter(|&&(x, v)| a[x] == v).count() <= 1
                        }));
                    }
                }
            }
            let brute_sat = (0..(1usize << n)).any(|mask| {
                let a: Vec<bool> = (0..n).map(|i| (mask >> i) & 1 == 1).collect();
                checks.iter().all(|f| f(&a))
            });
            let sol = ts.solve();
            assert_eq!(sol.is_some(), brute_sat);
            if let Some(a) = sol {
                assert_eq!(a.len(), n);
                assert!(checks.iter().all(|f| f(&a)));
            }
        }
    }
}
