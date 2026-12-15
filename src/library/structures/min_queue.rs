use crate::library::structures::segment_trees::monoid::Monoid;

/// Two-stack sliding/FIFO queue maintaining an associative `Monoid` aggregate in O(1) amortized time.
/// `query()` combines elements in FIFO order (front to back) and returns `M::id()` when empty.
#[derive(Clone, Debug)]
pub struct AggQueue<M: Monoid> {
    front: Vec<(M::Val, M::Val)>,
    back: Vec<(M::Val, M::Val)>,
}

impl<M: Monoid> Default for AggQueue<M> {
    fn default() -> Self {
        Self::new()
    }
}

impl<M: Monoid> AggQueue<M> {
    pub fn new() -> Self {
        Self {
            front: Vec::new(),
            back: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.front.len() + self.back.len()
    }

    pub fn is_empty(&self) -> bool {
        self.front.is_empty() && self.back.is_empty()
    }

    pub fn push(&mut self, v: M::Val) {
        let agg = match self.back.last() {
            Some(&(_, prev)) => M::op(prev, v),
            None => v,
        };
        self.back.push((v, agg));
    }

    pub fn pop(&mut self) -> Option<M::Val> {
        if self.front.is_empty() {
            while let Some((v, _)) = self.back.pop() {
                let agg = match self.front.last() {
                    Some(&(_, prev)) => M::op(v, prev),
                    None => v,
                };
                self.front.push((v, agg));
            }
        }
        self.front.pop().map(|(v, _)| v)
    }

    /// Aggregate of all elements currently in the queue (front to back).
    pub fn query(&self) -> M::Val {
        match (self.front.last(), self.back.last()) {
            (Some(&(_, f)), Some(&(_, b))) => M::op(f, b),
            (Some(&(_, f)), None) => f,
            (None, Some(&(_, b))) => b,
            (None, None) => M::id(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::VecDeque;

    struct Affine;
    impl Monoid for Affine {
        type Val = (i64, i64);
        fn id() -> Self::Val {
            (1, 0)
        }
        fn op(a: Self::Val, b: Self::Val) -> Self::Val {
            const MOD: i64 = 1_000_000_007;
            // Apply `a` then `b` (non-commutative): b(a(x)) = b.0 * (a.0 * x + a.1) + b.1
            ((a.0 * b.0) % MOD, (a.1 * b.0 + b.1) % MOD)
        }
    }

    #[test]
    fn random_vs_vecdeque_non_commutative() {
        let mut seed = 0x243f_6a88_85a3_08d3u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };

        let mut q = AggQueue::<Affine>::new();
        let mut brute = VecDeque::new();

        for _ in 0..2000 {
            if brute.is_empty() || next() % 3 != 0 {
                let a = (next() % 1000) as i64;
                let b = (next() % 1000) as i64;
                q.push((a, b));
                brute.push_back((a, b));
            } else {
                assert_eq!(q.pop(), brute.pop_front());
            }
            assert_eq!(q.len(), brute.len());
            assert_eq!(q.is_empty(), brute.is_empty());
            let expected = brute.iter().copied().fold(Affine::id(), Affine::op);
            assert_eq!(q.query(), expected);
        }
    }
}
