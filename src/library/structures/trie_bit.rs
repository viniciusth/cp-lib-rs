/// Bit trie of depth `N` (MSBs first) with per-node auxiliary data `T`.
/// Implement `TrieInserter` and `TrieSearcher` for custom queries; `remove(x)` requires `x` was inserted.
pub struct TrieBit<const N: usize, T: Default> {
    trie: Vec<[usize; 2]>,
    cnt: Vec<usize>,
    data: Vec<T>,
}

/// Hook for maintaining per-node metadata during insert/remove (`depth == 0` is a leaf).
pub trait TrieInserter<T> {
    fn insert(&mut self, _data: &mut T, _input: i64, _depth: usize) {}
    fn remove(&mut self, _data: &mut T, _input: i64, _depth: usize) {}
}

/// Traversal predicate/visitor (`depth == 0` is a leaf; `bit_depth` is the next bit index).
pub trait TrieSearcher<T> {
    fn process(&mut self, data: &mut T, depth: usize, current_value: i64);
    fn go_left(&mut self, data: &mut T, bit_depth: usize, current_value: i64) -> bool;
    fn go_right(&mut self, data: &mut T, bit_depth: usize, current_value: i64) -> bool;
}

impl<const N: usize, T: Default> TrieBit<N, T> {
    pub fn new() -> Self {
        Self {
            trie: vec![[0; 2]; 1],
            cnt: vec![0; 1],
            // didn't use macro because rust-analyzer was saying it was unsafe lol
            data: Vec::from([T::default()]),
        }
    }

    fn can(&self, idx: usize, bit: usize) -> bool {
        self.trie[idx][bit] != 0 && self.cnt[self.trie[idx][bit]] > 0
    }

    pub fn insert(&mut self, x: i64, inserter: &mut impl TrieInserter<T>) {
        let mut v = 0;
        self.cnt[v] += 1;
        inserter.insert(&mut self.data[v], x, N);
        for i in (0..N).rev() {
            let bit = (x >> i) & 1;
            if !self.can(v, bit as usize) {
                self.trie.push([0; 2]);
                self.cnt.push(0);
                self.data.push(T::default());
                self.trie[v][bit as usize] = self.trie.len() - 1;
            }
            v = self.trie[v][bit as usize] as usize;
            self.cnt[v] += 1;
            inserter.insert(&mut self.data[v], x, i);
        }
    }

    pub fn remove(&mut self, x: i64, inserter: &mut impl TrieInserter<T>) {
        let mut v = 0;
        self.cnt[v] -= 1;
        inserter.remove(&mut self.data[v], x, N);
        for i in (0..N).rev() {
            let bit = (x >> i) & 1;
            v = self.trie[v][bit as usize] as usize;
            self.cnt[v] -= 1;
            inserter.remove(&mut self.data[v], x, i);
        }
    }

    pub fn search(&mut self, searcher: &mut impl TrieSearcher<T>) {
        self.search_impl(0, N, 0, searcher);
    }

    fn search_impl(
        &mut self,
        v: usize,
        depth: usize,
        value: i64,
        searcher: &mut impl TrieSearcher<T>,
    ) {
        searcher.process(&mut self.data[v], depth, value);
        if depth == 0 {
            assert!(
                !self.can(v, 0) && !self.can(v, 1),
                "leaves should have no children."
            );
            return;
        }

        if self.can(v, 0) && searcher.go_left(&mut self.data[v], depth - 1, value) {
            self.search_impl(self.trie[v][0], depth - 1, value << 1, searcher);
        }

        if self.can(v, 1) && searcher.go_right(&mut self.data[v], depth - 1, value) {
            self.search_impl(self.trie[v][1], depth - 1, value << 1 | 1, searcher);
        }
    }
}

pub struct DefaultTrieInserter {}
impl<T> TrieInserter<T> for DefaultTrieInserter {}
