use crate::library::structures::segment_trees::monoid::Monoid;

/// Disjoint sparse table for static range queries over any associative `Monoid` (no idempotency needed).
/// 0-indexed, half-open `[l, r)`. O(n log n) build and memory, O(1) per query.
#[derive(Clone, Debug)]
pub struct DisjointSparseTable<M: Monoid> {
    n: usize,
    table: Vec<Vec<M::Val>>,
}

impl<M: Monoid> DisjointSparseTable<M> {
    pub fn new(a: &[M::Val]) -> Self {
        let n = a.len();
        let size = n.max(1).next_power_of_two();
        let levels = (size.trailing_zeros() as usize).max(1);
        let mut table = vec![vec![M::id(); size]; levels];
        table[0][..n].copy_from_slice(a);

        for h in 1..levels {
            let half = 1usize << h;
            let step = half << 1;
            let mut start = 0;
            while start < size {
                let mid = start + half;
                let end = start + step;
                table[h][mid - 1] = table[0][mid - 1];
                for i in (start..mid - 1).rev() {
                    table[h][i] = M::op(table[0][i], table[h][i + 1]);
                }
                table[h][mid] = table[0][mid];
                for i in mid + 1..end {
                    table[h][i] = M::op(table[h][i - 1], table[0][i]);
                }
                start = end;
            }
        }

        Self { n, table }
    }

    /// Queries the monoid product over `[l, r)`. Panics if `l > r` or `r > n`.
    pub fn query(&self, l: usize, r: usize) -> M::Val {
        assert!(
            l <= r && r <= self.n,
            "invalid range [{l}, {r}) for len {}",
            self.n
        );
        if l == r {
            return M::id();
        }
        if l + 1 == r {
            return self.table[0][l];
        }
        let r_inc = r - 1;
        let h = (usize::BITS - 1 - (l ^ r_inc).leading_zeros()) as usize;
        M::op(self.table[h][l], self.table[h][r_inc])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Mat2x2;
    impl Monoid for Mat2x2 {
        type Val = [[i64; 2]; 2];
        fn id() -> Self::Val {
            [[1, 0], [0, 1]]
        }
        fn op(a: Self::Val, b: Self::Val) -> Self::Val {
            const MOD: i64 = 1_000_000_007;
            let mut c = [[0; 2]; 2];
            for i in 0..2 {
                for k in 0..2 {
                    for j in 0..2 {
                        c[i][j] = (c[i][j] + a[i][k] * b[k][j]) % MOD;
                    }
                }
            }
            c
        }
    }

    #[test]
    fn empty_and_single() {
        let dst0 = DisjointSparseTable::<Mat2x2>::new(&[]);
        assert_eq!(dst0.query(0, 0), Mat2x2::id());

        let m = [[2, 3], [5, 7]];
        let dst1 = DisjointSparseTable::<Mat2x2>::new(&[m]);
        assert_eq!(dst1.query(0, 0), Mat2x2::id());
        assert_eq!(dst1.query(1, 1), Mat2x2::id());
        assert_eq!(dst1.query(0, 1), m);
    }

    #[test]
    fn random_sizes_non_commutative() {
        let mut seed = 0x1357_9bdf_2468_ace0u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };

        for n in [1, 2, 3, 4, 5, 7, 8, 13, 16, 25, 33] {
            let a: Vec<[[i64; 2]; 2]> = (0..n)
                .map(|_| {
                    [
                        [(next() % 100) as i64, (next() % 100) as i64],
                        [(next() % 100) as i64, (next() % 100) as i64],
                    ]
                })
                .collect();
            let dst = DisjointSparseTable::<Mat2x2>::new(&a);
            for l in 0..=n {
                let mut acc = Mat2x2::id();
                assert_eq!(dst.query(l, l), acc);
                for r in l + 1..=n {
                    acc = Mat2x2::op(acc, a[r - 1]);
                    assert_eq!(dst.query(l, r), acc);
                }
            }
        }
    }
}
