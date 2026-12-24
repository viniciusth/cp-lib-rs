use std::collections::VecDeque;

/// Aho-Corasick automaton over fixed alphabet `[base, base + ALPHA)` on `&[u8]`.
/// Call `add_pattern` for all non-empty patterns, then `build()` once before querying.
#[derive(Debug, Clone)]
pub struct AhoCorasick<const ALPHA: usize = 26> {
    base: u8,
    next: Vec<[usize; ALPHA]>,
    fail: Vec<usize>,
    out: Vec<Vec<usize>>,
    out_link: Vec<usize>,
    bfs_order: Vec<usize>,
    num_patterns: usize,
    built: bool,
}

impl<const ALPHA: usize> AhoCorasick<ALPHA> {
    pub fn new(base: u8) -> Self {
        Self {
            base,
            next: vec![[0; ALPHA]],
            fail: vec![0],
            out: vec![Vec::new()],
            out_link: vec![0],
            bfs_order: Vec::new(),
            num_patterns: 0,
            built: false,
        }
    }

    /// Inserts a non-empty pattern and returns its 0-indexed pattern id.
    pub fn add_pattern(&mut self, pat: &[u8]) -> usize {
        assert!(!pat.is_empty(), "patterns must be non-empty");
        assert!(!self.built, "cannot add patterns after build()");
        let mut u = 0;
        for &b in pat {
            assert!(b >= self.base, "byte below base");
            let c = (b - self.base) as usize;
            assert!(c < ALPHA, "byte outside alphabet");
            if self.next[u][c] == 0 {
                self.next[u][c] = self.next.len();
                self.next.push([0; ALPHA]);
                self.fail.push(0);
                self.out.push(Vec::new());
                self.out_link.push(0);
            }
            u = self.next[u][c];
        }
        let id = self.num_patterns;
        self.num_patterns += 1;
        self.out[u].push(id);
        id
    }

    pub fn build(&mut self) {
        self.bfs_order.clear();
        let mut q = VecDeque::new();
        for c in 0..ALPHA {
            let v = self.next[0][c];
            if v != 0 {
                self.fail[v] = 0;
                self.out_link[v] = 0;
                q.push_back(v);
                self.bfs_order.push(v);
            }
        }
        while let Some(u) = q.pop_front() {
            for c in 0..ALPHA {
                let v = self.next[u][c];
                if v != 0 {
                    let f = self.next[self.fail[u]][c];
                    self.fail[v] = f;
                    self.out_link[v] = if !self.out[f].is_empty() {
                        f
                    } else {
                        self.out_link[f]
                    };
                    q.push_back(v);
                    self.bfs_order.push(v);
                } else {
                    self.next[u][c] = self.next[self.fail[u]][c];
                }
            }
        }
        self.built = true;
    }

    pub fn next_state(&self, state: usize, ch: u8) -> usize {
        debug_assert!(self.built, "call build() before querying");
        let c = (ch - self.base) as usize;
        self.next[state][c]
    }

    /// Returns `(end_pos, pat_id)` for every match, where `end_pos` is 0-indexed inclusive in `text`.
    pub fn find_all(&self, text: &[u8]) -> Vec<(usize, usize)> {
        assert!(self.built, "call build() before find_all()");
        let mut res = Vec::new();
        let mut state = 0;
        for (i, &b) in text.iter().enumerate() {
            state = self.next_state(state, b);
            let mut u = if !self.out[state].is_empty() {
                state
            } else {
                self.out_link[state]
            };
            while u != 0 {
                for &pid in &self.out[u] {
                    res.push((i, pid));
                }
                u = self.out_link[u];
            }
        }
        res
    }

    /// Counts occurrences of each pattern id in O(|text| + sum|pat| * ALPHA) via fail-tree reverse BFS.
    pub fn count_matches_per_pattern(&self, text: &[u8]) -> Vec<usize> {
        assert!(
            self.built,
            "call build() before count_matches_per_pattern()"
        );
        let mut cnt = vec![0usize; self.next.len()];
        let mut state = 0;
        for &b in text {
            state = self.next_state(state, b);
            cnt[state] += 1;
        }
        for &u in self.bfs_order.iter().rev() {
            cnt[self.fail[u]] += cnt[u];
        }
        let mut ans = vec![0usize; self.num_patterns];
        for (u, pids) in self.out.iter().enumerate() {
            if cnt[u] > 0 {
                for &pid in pids {
                    ans[pid] += cnt[u];
                }
            }
        }
        ans
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_aho_corasick() {
        let mut ac = AhoCorasick::<26>::new(b'a');
        let p0 = ac.add_pattern(b"he");
        let p1 = ac.add_pattern(b"she");
        let p2 = ac.add_pattern(b"his");
        let p3 = ac.add_pattern(b"hers");
        let p4 = ac.add_pattern(b"he"); // duplicate pattern
        ac.build();

        assert_eq!((p0, p1, p2, p3, p4), (0, 1, 2, 3, 4));
        let text = b"ahishers";
        let mut matches = ac.find_all(text);
        matches.sort_unstable();
        assert_eq!(matches, vec![(3, 2), (5, 0), (5, 1), (5, 4), (7, 3)]);
        assert_eq!(ac.count_matches_per_pattern(text), vec![1, 1, 1, 1, 1]);
    }

    #[test]
    fn random_aho_corasick() {
        let mut rng = StdRng::seed_from_u64(404);
        for _ in 0..200 {
            let num_pats = rng.gen_range(1..=15);
            let mut pats = Vec::with_capacity(num_pats);
            let mut ac = AhoCorasick::<4>::new(b'a');
            for id in 0..num_pats {
                let len = rng.gen_range(1..=8);
                let pat: Vec<u8> = (0..len).map(|_| b'a' + rng.gen_range(0..4)).collect();
                assert_eq!(ac.add_pattern(&pat), id);
                pats.push(pat);
            }
            ac.build();

            let text_len = rng.gen_range(0..=80);
            let text: Vec<u8> = (0..text_len).map(|_| b'a' + rng.gen_range(0..4)).collect();

            let mut expected_matches = Vec::new();
            let mut expected_counts = vec![0usize; num_pats];
            for (pid, pat) in pats.iter().enumerate() {
                for end in pat.len() - 1..text.len() {
                    if &text[end + 1 - pat.len()..=end] == pat.as_slice() {
                        expected_matches.push((end, pid));
                        expected_counts[pid] += 1;
                    }
                }
            }
            expected_matches.sort_unstable();

            let mut got_matches = ac.find_all(&text);
            got_matches.sort_unstable();
            assert_eq!(got_matches, expected_matches);
            assert_eq!(ac.count_matches_per_pattern(&text), expected_counts);
        }
    }
}
