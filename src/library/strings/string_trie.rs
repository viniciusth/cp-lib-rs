/// Multiset prefix tree (trie) over byte slices in alphabet `[base, base + ALPHA)`.
/// Supports duplicate insertions, safe `remove`, exact counts, and prefix counts in O(|s|).
#[derive(Debug, Clone)]
pub struct StringTrie<const ALPHA: usize = 26> {
    base: u8,
    nodes: Vec<Node<ALPHA>>,
}

#[derive(Debug, Clone)]
struct Node<const ALPHA: usize> {
    next: [usize; ALPHA],
    pass: usize,
    end: usize,
}

impl<const ALPHA: usize> Node<ALPHA> {
    fn new() -> Self {
        Self {
            next: [0; ALPHA],
            pass: 0,
            end: 0,
        }
    }
}

impl<const ALPHA: usize> StringTrie<ALPHA> {
    pub fn new(base: u8) -> Self {
        Self {
            base,
            nodes: vec![Node::new()],
        }
    }

    pub fn insert(&mut self, s: &[u8]) {
        let mut u = 0;
        self.nodes[u].pass += 1;
        for &b in s {
            assert!(b >= self.base, "byte below base");
            let c = (b - self.base) as usize;
            assert!(c < ALPHA, "byte outside alphabet");
            if self.nodes[u].next[c] == 0 {
                let idx = self.nodes.len();
                self.nodes.push(Node::new());
                self.nodes[u].next[c] = idx;
            }
            u = self.nodes[u].next[c];
            self.nodes[u].pass += 1;
        }
        self.nodes[u].end += 1;
    }

    /// Removes one occurrence of `s` if present, returning `true` if removed.
    pub fn remove(&mut self, s: &[u8]) -> bool {
        if self.count_exact(s) == 0 {
            return false;
        }
        let mut u = 0;
        self.nodes[u].pass -= 1;
        for &b in s {
            let c = (b - self.base) as usize;
            u = self.nodes[u].next[c];
            self.nodes[u].pass -= 1;
        }
        self.nodes[u].end -= 1;
        true
    }

    pub fn count_exact(&self, s: &[u8]) -> usize {
        self.find_node(s).map_or(0, |u| self.nodes[u].end)
    }

    pub fn count_prefix(&self, pref: &[u8]) -> usize {
        self.find_node(pref).map_or(0, |u| self.nodes[u].pass)
    }

    fn find_node(&self, s: &[u8]) -> Option<usize> {
        let mut u = 0;
        for &b in s {
            if b < self.base {
                return None;
            }
            let c = (b - self.base) as usize;
            if c >= ALPHA || self.nodes[u].next[c] == 0 {
                return None;
            }
            u = self.nodes[u].next[c];
        }
        Some(u)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::HashMap;

    #[test]
    fn unit_string_trie() {
        let mut trie = StringTrie::<26>::new(b'a');
        assert_eq!(trie.count_exact(b""), 0);
        assert_eq!(trie.count_prefix(b""), 0);
        assert!(!trie.remove(b"abc"));

        trie.insert(b"apple");
        trie.insert(b"apple");
        trie.insert(b"app");
        trie.insert(b"");
        assert_eq!(trie.count_exact(b"apple"), 2);
        assert_eq!(trie.count_exact(b"app"), 1);
        assert_eq!(trie.count_exact(b""), 1);
        assert_eq!(trie.count_prefix(b"app"), 3);
        assert_eq!(trie.count_prefix(b""), 4);

        assert!(trie.remove(b"apple"));
        assert_eq!(trie.count_exact(b"apple"), 1);
        assert_eq!(trie.count_prefix(b"app"), 2);
        assert!(trie.remove(b"apple"));
        assert!(!trie.remove(b"apple"));
        assert_eq!(trie.count_exact(b"apple"), 0);
        assert_eq!(trie.count_prefix(b"appl"), 0);
        assert_eq!(trie.count_prefix(b"app"), 1);
        assert!(trie.remove(b""));
        assert_eq!(trie.count_exact(b""), 0);
    }

    #[test]
    fn random_string_trie() {
        let mut rng = StdRng::seed_from_u64(505);
        let mut trie = StringTrie::<4>::new(b'a');
        let mut map: HashMap<Vec<u8>, usize> = HashMap::new();

        for _ in 0..1000 {
            let len = rng.gen_range(0..=6);
            let s: Vec<u8> = (0..len).map(|_| b'a' + rng.gen_range(0..4)).collect();
            match rng.gen_range(0..4) {
                0 => {
                    trie.insert(&s);
                    *map.entry(s).or_insert(0) += 1;
                }
                1 => {
                    let got = trie.remove(&s);
                    let exp = if let Some(c) = map.get_mut(&s) {
                        if *c > 0 {
                            *c -= 1;
                            true
                        } else {
                            false
                        }
                    } else {
                        false
                    };
                    assert_eq!(got, exp);
                }
                2 => {
                    let exp = *map.get(&s).unwrap_or(&0);
                    assert_eq!(trie.count_exact(&s), exp);
                }
                _ => {
                    let exp: usize = map
                        .iter()
                        .filter(|(k, &v)| v > 0 && k.starts_with(&s))
                        .map(|(_, &v)| v)
                        .sum();
                    assert_eq!(trie.count_prefix(&s), exp);
                }
            }
        }
    }
}
