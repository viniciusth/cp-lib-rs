use std::ops::{Index, IndexMut};

use crate::library::math::{
    field::Field,
    fraction::{FracInt, Fraction},
    ring::Ring,
};
use crate::library::numerical::modular_int::ModInt;

/// Field element supporting zero-testing and pivot magnitude selection for Gaussian elimination.
/// Exact types (`ModInt`, `Fraction`) test `== 0`; floats (`f64`, `f32`) use epsilon tolerance and partial pivoting.
pub trait Pivot: Field {
    fn is_zero_pivot(&self) -> bool;
    fn pivot_score(&self) -> f64;
}

impl<const MOD: u32> Pivot for ModInt<MOD> {
    fn is_zero_pivot(&self) -> bool {
        self.0 == 0
    }

    fn pivot_score(&self) -> f64 {
        if self.0 == 0 {
            0.0
        } else {
            1.0
        }
    }
}

impl<T: FracInt> Pivot for Fraction<T> {
    fn is_zero_pivot(&self) -> bool {
        self.num == T::from_i128(0)
    }

    fn pivot_score(&self) -> f64 {
        if self.num == T::from_i128(0) {
            0.0
        } else {
            1.0
        }
    }
}

impl Pivot for f64 {
    fn is_zero_pivot(&self) -> bool {
        self.abs() < 1e-12
    }

    fn pivot_score(&self) -> f64 {
        self.abs()
    }
}

impl Pivot for f32 {
    fn is_zero_pivot(&self) -> bool {
        self.abs() < 1e-6
    }

    fn pivot_score(&self) -> f64 {
        self.abs() as f64
    }
}

/// Dense row-major `rows x cols` matrix over a `Ring` (or `Pivot` field for elimination).
/// 0-indexed (`m[r][c]`). For `f64`/`f32`, elimination uses partial pivoting with epsilon `1e-12`/`1e-6`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Matrix<T> {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<T>,
}

impl<T> Index<usize> for Matrix<T> {
    type Output = [T];

    fn index(&self, r: usize) -> &[T] {
        assert!(
            r < self.rows,
            "row index {r} out of bounds for {}",
            self.rows
        );
        let start = r * self.cols;
        &self.data[start..start + self.cols]
    }
}

impl<T> IndexMut<usize> for Matrix<T> {
    fn index_mut(&mut self, r: usize) -> &mut [T] {
        assert!(
            r < self.rows,
            "row index {r} out of bounds for {}",
            self.rows
        );
        let start = r * self.cols;
        &mut self.data[start..start + self.cols]
    }
}

impl<T: Ring> Matrix<T> {
    pub fn new(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![T::zero(); rows * cols],
        }
    }

    pub fn identity(n: usize) -> Self {
        let mut m = Self::new(n, n);
        for i in 0..n {
            m[i][i] = T::one();
        }
        m
    }

    pub fn from_vec(v: Vec<Vec<T>>) -> Self {
        if v.is_empty() {
            return Self::new(0, 0);
        }
        let rows = v.len();
        let cols = v[0].len();
        let mut data = Vec::with_capacity(rows * cols);
        for row in v {
            assert_eq!(row.len(), cols, "ragged matrix rows");
            data.extend(row);
        }
        Self { rows, cols, data }
    }

    pub fn to_vec(&self) -> Vec<Vec<T>> {
        (0..self.rows).map(|r| self[r].to_vec()).collect()
    }

    pub fn transpose(&self) -> Self {
        let mut res = Self::new(self.cols, self.rows);
        for r in 0..self.rows {
            for c in 0..self.cols {
                res[c][r] = self[r][c].clone();
            }
        }
        res
    }

    pub fn swap_rows(&mut self, r1: usize, r2: usize) {
        if r1 == r2 {
            return;
        }
        assert!(r1 < self.rows && r2 < self.rows);
        let (a, b) = if r1 < r2 { (r1, r2) } else { (r2, r1) };
        let (head, tail) = self.data.split_at_mut(b * self.cols);
        head[a * self.cols..(a + 1) * self.cols].swap_with_slice(&mut tail[..self.cols]);
    }

    pub fn add(&self, rhs: &Self) -> Self {
        assert_eq!((self.rows, self.cols), (rhs.rows, rhs.cols));
        let data = self
            .data
            .iter()
            .zip(&rhs.data)
            .map(|(a, b)| a.clone() + b.clone())
            .collect();
        Self {
            rows: self.rows,
            cols: self.cols,
            data,
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        assert_eq!((self.rows, self.cols), (rhs.rows, rhs.cols));
        let data = self
            .data
            .iter()
            .zip(&rhs.data)
            .map(|(a, b)| a.clone() - b.clone())
            .collect();
        Self {
            rows: self.rows,
            cols: self.cols,
            data,
        }
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        assert_eq!(self.cols, rhs.rows, "incompatible matrix dimensions");
        let mut res = Self::new(self.rows, rhs.cols);
        let zero = T::zero();
        for i in 0..self.rows {
            let row_i = i * self.cols;
            let res_i = i * rhs.cols;
            for k in 0..self.cols {
                let a = &self.data[row_i + k];
                if *a == zero {
                    continue;
                }
                let rhs_k = k * rhs.cols;
                for j in 0..rhs.cols {
                    let prod = a.clone() * rhs.data[rhs_k + j].clone();
                    res.data[res_i + j] = res.data[res_i + j].clone() + prod;
                }
            }
        }
        res
    }

    pub fn mul_vec(&self, v: &[T]) -> Vec<T> {
        assert_eq!(self.cols, v.len(), "incompatible vector length");
        let mut res = vec![T::zero(); self.rows];
        for i in 0..self.rows {
            let mut acc = T::zero();
            for j in 0..self.cols {
                acc = acc + self[i][j].clone() * v[j].clone();
            }
            res[i] = acc;
        }
        res
    }

    /// Matrix exponentiation `self^e` in O(n^3 log e).
    pub fn pow(&self, mut e: u64) -> Self {
        assert_eq!(self.rows, self.cols, "matrix power requires square matrix");
        let mut res = Self::identity(self.rows);
        let mut base = self.clone();
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        res
    }
}

impl<T: Pivot> Matrix<T> {
    fn rref_cols(&self, limit_cols: usize) -> (Self, Vec<usize>) {
        let mut mat = self.clone();
        let mut pivots = Vec::new();
        let mut r = 0;
        for c in 0..limit_cols {
            if r >= mat.rows {
                break;
            }
            let mut best_row = r;
            let mut best_score = mat[r][c].pivot_score();
            for i in (r + 1)..mat.rows {
                let s = mat[i][c].pivot_score();
                if s > best_score {
                    best_score = s;
                    best_row = i;
                }
            }
            if mat[best_row][c].is_zero_pivot() {
                continue;
            }
            mat.swap_rows(r, best_row);
            let inv_piv = T::one() / mat[r][c].clone();
            mat[r][c] = T::one();
            for j in (c + 1)..mat.cols {
                mat[r][j] = mat[r][j].clone() * inv_piv.clone();
            }
            for i in 0..mat.rows {
                if i == r {
                    continue;
                }
                if mat[i][c].is_zero_pivot() {
                    mat[i][c] = T::zero();
                    continue;
                }
                let factor = mat[i][c].clone();
                mat[i][c] = T::zero();
                for j in (c + 1)..mat.cols {
                    let sub = factor.clone() * mat[r][j].clone();
                    mat[i][j] = mat[i][j].clone() - sub;
                }
            }
            pivots.push(c);
            r += 1;
        }
        (mat, pivots)
    }

    /// Reduced row echelon form and pivot column indices in O(rows * cols * min(rows, cols)).
    pub fn rref(&self) -> (Self, Vec<usize>) {
        self.rref_cols(self.cols)
    }

    pub fn rank(&self) -> usize {
        self.rref().1.len()
    }

    /// Determinant in O(n^3).
    pub fn det(&self) -> T {
        assert_eq!(self.rows, self.cols, "determinant requires square matrix");
        let n = self.rows;
        let mut mat = self.clone();
        let mut det = T::one();
        for c in 0..n {
            let mut best_row = c;
            let mut best_score = mat[c][c].pivot_score();
            for i in (c + 1)..n {
                let s = mat[i][c].pivot_score();
                if s > best_score {
                    best_score = s;
                    best_row = i;
                }
            }
            if mat[best_row][c].is_zero_pivot() {
                return T::zero();
            }
            if best_row != c {
                mat.swap_rows(c, best_row);
                det = -det;
            }
            let piv = mat[c][c].clone();
            det = det * piv.clone();
            let inv_piv = T::one() / piv;
            for i in (c + 1)..n {
                if mat[i][c].is_zero_pivot() {
                    continue;
                }
                let factor = mat[i][c].clone() * inv_piv.clone();
                for j in (c + 1)..n {
                    let sub = factor.clone() * mat[c][j].clone();
                    mat[i][j] = mat[i][j].clone() - sub;
                }
            }
        }
        det
    }

    /// Matrix inverse in O(n^3), or `None` if singular.
    pub fn inv(&self) -> Option<Self> {
        assert_eq!(self.rows, self.cols, "inverse requires square matrix");
        let n = self.rows;
        let mut aug = Self::new(n, 2 * n);
        for i in 0..n {
            aug[i][..n].clone_from_slice(&self[i]);
            aug[i][n + i] = T::one();
        }
        let (reduced, pivots) = aug.rref_cols(n);
        if pivots.len() != n {
            return None;
        }
        let mut res = Self::new(n, n);
        for i in 0..n {
            res[i].clone_from_slice(&reduced[i][n..2 * n]);
        }
        Some(res)
    }

    /// Solves `A x = b`, returning `(particular_solution, nullspace_basis)` or `None` if inconsistent.
    pub fn solve_linear(&self, b: &[T]) -> Option<(Vec<T>, Vec<Vec<T>>)> {
        assert_eq!(b.len(), self.rows, "rhs length mismatch");
        let mut aug = Self::new(self.rows, self.cols + 1);
        for i in 0..self.rows {
            aug[i][..self.cols].clone_from_slice(&self[i]);
            aug[i][self.cols] = b[i].clone();
        }
        let (reduced, pivots) = aug.rref_cols(self.cols);
        for r in pivots.len()..self.rows {
            if !reduced[r][self.cols].is_zero_pivot() {
                return None;
            }
        }
        let mut particular = vec![T::zero(); self.cols];
        let mut is_pivot = vec![false; self.cols];
        for (row_idx, &pcol) in pivots.iter().enumerate() {
            particular[pcol] = reduced[row_idx][self.cols].clone();
            is_pivot[pcol] = true;
        }
        let mut basis = Vec::new();
        for f in 0..self.cols {
            if is_pivot[f] {
                continue;
            }
            let mut v = vec![T::zero(); self.cols];
            v[f] = T::one();
            for (row_idx, &pcol) in pivots.iter().enumerate() {
                v[pcol] = -reduced[row_idx][f].clone();
            }
            basis.push(v);
        }
        Some((particular, basis))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    const MOD: u32 = 998_244_353;
    type Mint = ModInt<MOD>;

    #[test]
    fn ring_ops_and_pow() {
        let a = Matrix::from_vec(vec![vec![1i64, 1], vec![1, 0]]);
        let f10 = a.pow(10);
        assert_eq!(f10[0][1], 55);
        assert_eq!(a.pow(0), Matrix::<i64>::identity(2));
        let b = Matrix::from_vec(vec![vec![2i64, -1], vec![0, 3]]);
        assert_eq!(a.add(&b), Matrix::from_vec(vec![vec![3, 0], vec![1, 3]]));
        assert_eq!(a.sub(&b), Matrix::from_vec(vec![vec![-1, 2], vec![1, -3]]));
        assert_eq!(a.transpose().to_vec(), vec![vec![1, 1], vec![1, 0]]);
    }

    #[test]
    fn random_modint_inv_det_solve() {
        let mut rng = StdRng::seed_from_u64(42);
        for _ in 0..60 {
            let n = rng.gen_range(1..=8);
            let mut v = vec![vec![Mint::new(0); n]; n];
            for row in &mut v {
                for x in row {
                    *x = Mint::new(rng.gen_range(0..MOD));
                }
            }
            let m = Matrix::from_vec(v);
            let b: Vec<Mint> = (0..n).map(|_| Mint::new(rng.gen_range(0..MOD))).collect();
            let det = m.det();
            if let Some(inv) = m.inv() {
                assert_ne!(det, Mint::zero());
                assert_eq!(m.mul(&inv), Matrix::identity(n));
                assert_eq!(inv.mul(&m), Matrix::identity(n));
                assert_eq!(m.rank(), n);
                let (sol, basis) = m.solve_linear(&b).unwrap();
                assert!(basis.is_empty());
                assert_eq!(m.mul_vec(&sol), b);
                assert_eq!(sol, inv.mul_vec(&b));
            } else {
                assert_eq!(det, Mint::zero());
                assert!(m.rank() < n);
            }
        }
    }

    #[test]
    fn random_rectangular_solve_modint_and_fraction() {
        let mut rng = StdRng::seed_from_u64(101);
        for _ in 0..60 {
            let rows = rng.gen_range(1..=7);
            let cols = rng.gen_range(1..=7);
            let a = Matrix::from_vec(
                (0..rows)
                    .map(|_| (0..cols).map(|_| Mint::new(rng.gen_range(0..7))).collect())
                    .collect(),
            );
            let planted: Vec<Mint> = (0..cols).map(|_| Mint::new(rng.gen_range(0..7))).collect();
            let b = a.mul_vec(&planted);
            let (part, basis) = a.solve_linear(&b).unwrap();
            assert_eq!(a.mul_vec(&part), b);
            assert_eq!(basis.len(), cols - a.rank());
            for v in &basis {
                assert_eq!(a.mul_vec(v), vec![Mint::zero(); rows]);
            }
            // Test linear combination of particular + basis
            let mut combined = part.clone();
            for (idx, v) in basis.iter().enumerate() {
                let c = Mint::new(idx as u32 + 2);
                for j in 0..cols {
                    combined[j] += c * v[j];
                }
            }
            assert_eq!(a.mul_vec(&combined), b);
        }

        // Exact Fraction<i64> test
        let af = Matrix::from_vec(vec![
            vec![Fraction::new(1i64, 2), Fraction::new(1, 3)],
            vec![Fraction::new(1, 4), Fraction::new(1, 5)],
        ]);
        let inv_af = af.inv().unwrap();
        assert_eq!(af.mul(&inv_af), Matrix::identity(2));
        assert_eq!(af.det(), Fraction::new(1, 60));
    }

    #[test]
    fn f64_det_inv_solve() {
        let mut rng = StdRng::seed_from_u64(2024);
        for _ in 0..40 {
            let n = rng.gen_range(1..=6);
            let a = Matrix::from_vec(
                (0..n)
                    .map(|_| (0..n).map(|_| rng.gen_range(-5.0..5.0)).collect())
                    .collect(),
            );
            if let Some(inv) = a.inv() {
                let prod = a.mul(&inv);
                let id = Matrix::<f64>::identity(n);
                for i in 0..n {
                    for j in 0..n {
                        assert!((prod[i][j] - id[i][j]).abs() < 1e-8);
                    }
                }
                let b: Vec<f64> = (0..n).map(|_| rng.gen_range(-5.0..5.0)).collect();
                let (x, basis) = a.solve_linear(&b).unwrap();
                assert!(basis.is_empty());
                let ax = a.mul_vec(&x);
                for i in 0..n {
                    assert!((ax[i] - b[i]).abs() < 1e-8);
                }
            }
        }
    }
}
