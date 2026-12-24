/// 1-indexed D-dimensional Fenwick tree for prefix queries under any associative, commutative
/// `op` (max, min, gcd, sum, ...). `add(i, x)` does `a[i] = op(a[i], x)`, or sets it if unset.
/// `query(i)` combines the set values of the box `[1, i]`, or returns `None` if there are none.
/// Indices are arrays: `Fenwick::new([n], op)`, `Fenwick::new([n, m], i64::max)`, ...
/// O(product of log n_d) calls to `op` per operation, O(product of n_d) memory.
#[derive(Clone, Debug)]
pub struct Fenwick<T, F, const D: usize> {
    pub dims: [usize; D],
    pub data: Vec<Option<T>>,
    op: F,
}

impl<T: Copy, F: Fn(T, T) -> T, const D: usize> Fenwick<T, F, D> {
    pub fn new(dims: [usize; D], op: F) -> Self {
        assert!(D >= 1, "Fenwick needs at least one dimension");
        let len = dims.iter().map(|&n| n + 1).product();
        Self {
            dims,
            data: vec![None; len],
            op,
        }
    }

    /// Does `a[idx] = op(a[idx], x)` (1-indexed).
    pub fn add(&mut self, idx: [usize; D], x: T) {
        assert!(
            (0..D).all(|d| idx[d] >= 1 && idx[d] <= self.dims[d]),
            "Fenwick::add index out of bounds"
        );
        self.add_axis(0, 0, &idx, x);
    }

    fn add_axis(&mut self, axis: usize, base: usize, idx: &[usize; D], x: T) {
        let n = self.dims[axis];
        let mut i = idx[axis];
        while i <= n {
            let k = base * (n + 1) + i;
            if axis + 1 == D {
                self.data[k] = Some(self.data[k].map_or(x, |v| (self.op)(v, x)));
            } else {
                self.add_axis(axis + 1, k, idx, x);
            }
            i += i & i.wrapping_neg();
        }
    }

    /// Combination of the set values in the box `[1, idx]` (`None` if there are none).
    pub fn query(&self, idx: [usize; D]) -> Option<T> {
        assert!(
            (0..D).all(|d| idx[d] <= self.dims[d]),
            "Fenwick::query index out of bounds"
        );
        let mut res = None;
        self.query_axis(0, 0, &idx, &mut res);
        res
    }

    fn query_axis(&self, axis: usize, base: usize, idx: &[usize; D], res: &mut Option<T>) {
        let mut i = idx[axis];
        while i > 0 {
            let k = base * (self.dims[axis] + 1) + i;
            if axis + 1 == D {
                if let Some(v) = self.data[k] {
                    *res = Some(res.map_or(v, |r| (self.op)(v, r)));
                }
            } else {
                self.query_axis(axis + 1, k, idx, res);
            }
            i -= i & i.wrapping_neg();
        }
    }

    /// Combination over the inclusive box `[lo, hi]`, for an `op` that can be undone:
    /// `inv(op(a, b), b) == a` (e.g. `|a, b| a - b` for sum, `|a, b| a ^ b` for xor).
    /// Do not use with max, min or gcd. Returns `None` if the box is empty (some `lo > hi`)
    /// or nothing is set in `[1, hi]`. O(2^D) queries.
    pub fn range(&self, lo: [usize; D], hi: [usize; D], inv: impl Fn(T, T) -> T) -> Option<T> {
        if (0..D).any(|d| lo[d] > hi[d]) {
            return None;
        }
        assert!((0..D).all(|d| lo[d] >= 1), "Fenwick::range is 1-indexed");
        let (mut plus, mut minus) = (None, None);
        // Inclusion-exclusion: bit `d` of `mask` picks the corner below `lo[d]`.
        for mask in 0..1usize << D {
            let corner =
                std::array::from_fn(|d| if mask >> d & 1 == 1 { lo[d] - 1 } else { hi[d] });
            let side = if mask.count_ones() % 2 == 0 {
                &mut plus
            } else {
                &mut minus
            };
            if let Some(v) = self.query(corner) {
                *side = Some(side.map_or(v, |s| (self.op)(s, v)));
            }
        }
        plus.map(|p| minus.map_or(p, |m| inv(p, m)))
    }
}

impl<T: Copy + PartialOrd, F: Fn(T, T) -> T, const D: usize> Fenwick<T, F, D> {
    /// Lexicographically smallest `idx` with `query(idx) >= Some(target)`, or `None` if there is none.
    /// Prefixes must be non-decreasing (max, or sum of non-negative values).
    /// Searches one axis at a time, O(product of log n_d) per axis.
    pub fn lower_bound(&self, target: T) -> Option<[usize; D]> {
        let mut idx = self.dims;
        if idx.contains(&0) || self.query(idx) < Some(target) {
            return None;
        }
        // Earlier axes are already fixed, later ones are still at their maximum.
        for axis in 0..D {
            let n = self.dims[axis];
            let mut pos = 0;
            let mut acc = None;
            let mut step = 1usize << n.ilog2();
            while step > 0 {
                let next = pos + step;
                if next <= n {
                    let mut cand = acc;
                    idx[axis] = next;
                    self.query_node(axis, 0, 0, &idx, &mut cand);
                    if cand < Some(target) {
                        pos = next;
                        acc = cand;
                    }
                }
                step >>= 1;
            }
            idx[axis] = pos + 1;
        }
        Some(idx)
    }

    /// Like `query_axis`, but on axis `pinned` visits only the node `idx[pinned]`.
    fn query_node(
        &self,
        pinned: usize,
        axis: usize,
        base: usize,
        idx: &[usize; D],
        res: &mut Option<T>,
    ) {
        let mut i = idx[axis];
        while i > 0 {
            let k = base * (self.dims[axis] + 1) + i;
            if axis + 1 == D {
                if let Some(v) = self.data[k] {
                    *res = Some(res.map_or(v, |r| (self.op)(r, v)));
                }
            } else {
                self.query_node(pinned, axis + 1, k, idx, res);
            }
            if axis == pinned {
                break;
            }
            i -= i & i.wrapping_neg();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    /// Random adds against a brute-force map, checking `query` (and `range` when `inv` is given).
    fn check<const D: usize>(
        seed: u64,
        max_side: usize,
        op: fn(i64, i64) -> i64,
        inv: Option<fn(i64, i64) -> i64>,
    ) {
        let mut rng = StdRng::seed_from_u64(seed);
        for _ in 0..100 {
            let dims: [usize; D] = std::array::from_fn(|_| rng.gen_range(1..=max_side));
            let mut ft = Fenwick::new(dims, op);
            let mut added: Vec<([usize; D], i64)> = Vec::new();
            for _ in 0..60 {
                if rng.gen_bool(0.3) {
                    let i = std::array::from_fn(|d| rng.gen_range(1..=dims[d]));
                    let x = rng.gen_range(-50..100);
                    ft.add(i, x);
                    added.push((i, x));
                    continue;
                }
                let brute = |lo: [usize; D], hi: [usize; D]| {
                    added
                        .iter()
                        .filter(|(p, _)| (0..D).all(|d| lo[d] <= p[d] && p[d] <= hi[d]))
                        .map(|&(_, x)| x)
                        .reduce(op)
                };
                let hi: [usize; D] = std::array::from_fn(|d| rng.gen_range(0..=dims[d]));
                assert_eq!(ft.query(hi), brute([1; D], hi));
                if let Some(inv) = inv {
                    let lo = std::array::from_fn(|d| rng.gen_range(1..=dims[d]));
                    let got = ft.range(lo, hi, inv);
                    if (0..D).any(|d| lo[d] > hi[d]) {
                        assert_eq!(got, None);
                    } else {
                        assert_eq!(got.unwrap_or(0), brute(lo, hi).unwrap_or(0));
                    }
                }
            }
        }
    }

    #[test]
    fn fenwick_vs_brute() {
        let sum: fn(i64, i64) -> i64 = |a, b| a + b;
        let sub: fn(i64, i64) -> i64 = |a, b| a - b;
        for (op, inv) in [
            (i64::max as fn(_, _) -> _, None),
            (i64::min, None),
            (sum, Some(sub)),
        ] {
            check::<1>(1, 30, op, inv);
            check::<2>(2, 8, op, inv);
            check::<3>(3, 5, op, inv);
        }
    }

    fn check_lower_bound<const D: usize>(seed: u64, max_side: usize, op: fn(u64, u64) -> u64) {
        let mut rng = StdRng::seed_from_u64(seed);
        for _ in 0..150 {
            let dims: [usize; D] = std::array::from_fn(|_| rng.gen_range(0..=max_side));
            let mut ft = Fenwick::new(dims, op);
            // Every index of the grid, in lexicographic order.
            let mut all = vec![[0usize; D]];
            for d in 0..D {
                all = all
                    .iter()
                    .flat_map(|&p| {
                        (1..=dims[d]).map(move |i| {
                            let mut q = p;
                            q[d] = i;
                            q
                        })
                    })
                    .collect();
            }
            for _ in 0..60 {
                if !all.is_empty() && rng.gen_bool(0.3) {
                    let i = all[rng.gen_range(0..all.len())];
                    ft.add(i, rng.gen_range(0..=15));
                } else {
                    let target = rng.gen_range(0..=60);
                    let expected = all.iter().copied().find(|&i| ft.query(i) >= Some(target));
                    assert_eq!(ft.lower_bound(target), expected);
                }
            }
        }
    }

    #[test]
    fn fenwick_lower_bound_vs_brute() {
        let ops: [fn(u64, u64) -> u64; 2] = [u64::max, |a, b| a + b];
        for op in ops {
            check_lower_bound::<1>(22, 40, op);
            check_lower_bound::<2>(23, 8, op);
            check_lower_bound::<3>(24, 5, op);
        }
    }
}
