use std::rc::Rc;

type SparseTableOperation<T> = Rc<dyn Fn(T, T) -> T>;

/// Lazy sparse table with on-demand memoized cell computation.
/// 0-indexed, inclusive `[l, r]`, `operation` must be associative and idempotent (e.g. min, max, gcd).
#[derive(Clone)]
pub struct LazySparseTable<T> {
    log2: Vec<usize>,
    table: Vec<Vec<T>>,
    computed: Vec<Vec<bool>>,
    operation: SparseTableOperation<T>,
}

impl<T: Default + Copy> LazySparseTable<T> {
    pub fn new(n: usize, operation: SparseTableOperation<T>) -> Self {
        let mut log2 = vec![0; n + 1];
        for i in 2..=n {
            log2[i] = log2[i / 2] + 1;
        }
        let levels = (log2[n] + 1).max(1);
        Self {
            log2,
            table: vec![vec![T::default(); n]; levels],
            computed: vec![vec![false; n]; levels],
            operation,
        }
    }

    pub fn set(&mut self, i: usize, v: T) {
        self.table[0][i] = v;
        self.computed[0][i] = true;
    }

    pub fn get(&mut self, l: usize, r: usize) -> T {
        let k = self.log2[r - l + 1];
        let f = self.get_impl(k, l);
        let s = self.get_impl(k, r + 1 - (1 << k));
        (self.operation)(f, s)
    }

    fn get_impl(&mut self, i: usize, j: usize) -> T {
        if self.computed[i][j] {
            return self.table[i][j];
        }
        let left = self.get_impl(i - 1, j);
        let right = self.get_impl(i - 1, j + (1 << (i - 1)));
        let res = (self.operation)(left, right);
        self.table[i][j] = res;
        self.computed[i][j] = true;
        res
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn min_and_gcd() {
        let arr = [12i64, 18, 6, 24, 9, 15];
        let mut st_min = LazySparseTable::new(arr.len(), Rc::new(|a: i64, b: i64| a.min(b)));
        let mut st_gcd = LazySparseTable::new(
            arr.len(),
            Rc::new(|mut a: i64, mut b: i64| {
                while b != 0 {
                    let t = a % b;
                    a = b;
                    b = t;
                }
                a
            }),
        );
        for (i, &v) in arr.iter().enumerate() {
            st_min.set(i, v);
            st_gcd.set(i, v);
        }
        for l in 0..arr.len() {
            for r in l..arr.len() {
                let want_min = *arr[l..=r].iter().min().unwrap();
                let want_gcd = arr[l..=r]
                    .iter()
                    .copied()
                    .reduce(|mut a, mut b| {
                        while b != 0 {
                            let t = a % b;
                            a = b;
                            b = t;
                        }
                        a
                    })
                    .unwrap();
                assert_eq!(st_min.get(l, r), want_min);
                assert_eq!(st_gcd.get(l, r), want_gcd);
            }
        }
    }
}
