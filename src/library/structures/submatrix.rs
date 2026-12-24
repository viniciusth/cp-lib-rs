use std::ops::{Add, Sub};

/// 2D prefix sums over a rectangular grid.
/// 0-indexed, half-open queries `sum(r1, c1, r2, c2)` over `[r1, r2) x [c1, c2)` in O(1).
#[derive(Clone, Debug)]
pub struct SubMatrix<T> {
    rows: usize,
    cols: usize,
    pref: Vec<T>,
}

impl<T: Copy + Default + Add<Output = T> + Sub<Output = T>> SubMatrix<T> {
    pub fn new(grid: &[Vec<T>]) -> Self {
        let rows = grid.len();
        let cols = grid.first().map_or(0, Vec::len);
        let stride = cols + 1;
        let mut pref = vec![T::default(); (rows + 1) * stride];
        for (r, row) in grid.iter().enumerate() {
            assert_eq!(row.len(), cols, "grid must be rectangular");
            for (c, &val) in row.iter().enumerate() {
                let top = pref[r * stride + c + 1];
                let left = pref[(r + 1) * stride + c];
                let corner = pref[r * stride + c];
                pref[(r + 1) * stride + c + 1] = val + top + (left - corner);
            }
        }
        Self { rows, cols, pref }
    }

    /// Returns the sum over `[r1, r2) x [c1, c2)`. Panics if out of bounds or inverted.
    pub fn sum(&self, r1: usize, c1: usize, r2: usize, c2: usize) -> T {
        assert!(
            r1 <= r2 && r2 <= self.rows,
            "invalid row range [{r1}, {r2})"
        );
        assert!(
            c1 <= c2 && c2 <= self.cols,
            "invalid col range [{c1}, {c2})"
        );
        let stride = self.cols + 1;
        (self.pref[r2 * stride + c2] - self.pref[r1 * stride + c2])
            - (self.pref[r2 * stride + c1] - self.pref[r1 * stride + c1])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_grid() {
        let sm = SubMatrix::<i64>::new(&[]);
        assert_eq!(sm.sum(0, 0, 0, 0), 0);
        let sm2 = SubMatrix::<i64>::new(&[vec![], vec![]]);
        assert_eq!(sm2.sum(0, 0, 2, 0), 0);
    }

    #[test]
    fn random_signed_and_unsigned_vs_brute() {
        let mut seed = 0xabcdef01_23456789u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };

        for _ in 0..25 {
            let rows = (next() % 10 + 1) as usize;
            let cols = (next() % 10 + 1) as usize;
            let grid_i: Vec<Vec<i64>> = (0..rows)
                .map(|_| (0..cols).map(|_| (next() % 201) as i64 - 100).collect())
                .collect();
            let grid_u: Vec<Vec<u64>> = (0..rows)
                .map(|_| (0..cols).map(|_| next() % 1000).collect())
                .collect();
            let sm_i = SubMatrix::new(&grid_i);
            let sm_u = SubMatrix::new(&grid_u);

            for r1 in 0..=rows {
                for r2 in r1..=rows {
                    for c1 in 0..=cols {
                        for c2 in c1..=cols {
                            let mut want_i = 0i64;
                            let mut want_u = 0u64;
                            for r in r1..r2 {
                                for c in c1..c2 {
                                    want_i += grid_i[r][c];
                                    want_u += grid_u[r][c];
                                }
                            }
                            assert_eq!(sm_i.sum(r1, c1, r2, c2), want_i);
                            assert_eq!(sm_u.sum(r1, c1, r2, c2), want_u);
                        }
                    }
                }
            }
        }
    }
}
