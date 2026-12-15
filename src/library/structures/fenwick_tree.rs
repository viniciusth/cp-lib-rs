use std::ops::{Add, AddAssign, Mul, Sub};

/// 1-indexed Fenwick tree for prefix maximum over `1..=n`.
/// Values only grow: `add(i, x)` sets `a[i] = max(a[i], x)`.
/// `max(i)` returns `max(0, a[1..=i])` (`0` if `i == 0` or all values `< 0`).
#[derive(Clone, Debug)]
pub struct PrefixMaxFenwick {
    pub n: usize,
    pub data: Vec<i64>,
}

impl PrefixMaxFenwick {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            data: vec![0; n + 1],
        }
    }

    /// Sets `a[i] = max(a[i], x)` (1-indexed).
    pub fn add(&mut self, mut i: usize, x: i64) {
        assert!(i >= 1, "PrefixMaxFenwick::add is 1-indexed");
        while i <= self.n {
            self.data[i] = self.data[i].max(x);
            i += i & i.wrapping_neg();
        }
    }

    /// Maximum over `0` and `a[1..=i]`.
    pub fn max(&self, mut i: usize) -> i64 {
        let mut res = 0;
        while i > 0 {
            res = res.max(self.data[i]);
            i -= i & i.wrapping_neg();
        }
        res
    }
}

/// 2D Fenwick tree for prefix maximum, 1-indexed like [`PrefixMaxFenwick`].
/// Values only grow: `add(i, j, x)` does `a[i][j] = max(a[i][j], x)`.
/// `max(i, j)` is the max over `a[1..=i][1..=j]`, or `i64::MIN` if nothing was added there.
/// O(log n * log m) per operation, O(n * m) memory.
#[derive(Clone, Debug)]
pub struct PrefixMaxFenwick2D {
    pub n: usize,
    pub m: usize,
    pub data: Vec<i64>,
}

impl PrefixMaxFenwick2D {
    pub fn new(n: usize, m: usize) -> Self {
        Self {
            n,
            m,
            data: vec![i64::MIN; (n + 1) * (m + 1)],
        }
    }

    /// Sets `a[i][j] = max(a[i][j], x)` (1-indexed).
    pub fn add(&mut self, mut i: usize, j: usize, x: i64) {
        assert!(i >= 1 && j >= 1, "PrefixMaxFenwick2D::add is 1-indexed");
        while i <= self.n {
            let mut j = j;
            while j <= self.m {
                let k = i * (self.m + 1) + j;
                self.data[k] = self.data[k].max(x);
                j += j & j.wrapping_neg();
            }
            i += i & i.wrapping_neg();
        }
    }

    /// Maximum over `a[1..=i][1..=j]` (`i64::MIN` if `i == 0 || j == 0`).
    pub fn max(&self, mut i: usize, j: usize) -> i64 {
        let mut res = i64::MIN;
        while i > 0 {
            let mut j = j;
            while j > 0 {
                res = res.max(self.data[i * (self.m + 1) + j]);
                j -= j & j.wrapping_neg();
            }
            i -= i & i.wrapping_neg();
        }
        res
    }
}

/// 1-indexed Fenwick tree (BIT) for point-add and prefix/range sums over `1..=n`.
/// `range(l, r)` is inclusive `[l, r]`; `lower_bound` requires non-negative values.
/// O(log n) per operation, O(n) memory.
#[derive(Clone, Debug)]
pub struct Fenwick<T> {
    pub n: usize,
    pub data: Vec<T>,
}

impl<T: Default + Copy> Fenwick<T> {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            data: vec![T::default(); n + 1],
        }
    }
}

impl<T: Default + Copy + AddAssign> Fenwick<T> {
    /// Does `a[i] += x` (1-indexed).
    pub fn add(&mut self, mut i: usize, x: T) {
        assert!(i >= 1 && i <= self.n, "Fenwick::add index out of bounds");
        while i <= self.n {
            self.data[i] += x;
            i += i & i.wrapping_neg();
        }
    }

    /// Prefix sum over `1..=i` (returns `0` when `i == 0`).
    pub fn prefix(&self, mut i: usize) -> T {
        assert!(i <= self.n, "Fenwick::prefix index out of bounds");
        let mut res = T::default();
        while i > 0 {
            res += self.data[i];
            i -= i & i.wrapping_neg();
        }
        res
    }
}

impl<T: Default + Copy + AddAssign + Sub<Output = T>> Fenwick<T> {
    /// Sum over inclusive `[l, r]` (returns `0` when `l > r`).
    pub fn range(&self, l: usize, r: usize) -> T {
        if l > r {
            return T::default();
        }
        assert!(l >= 1 && r <= self.n, "Fenwick::range out of bounds");
        self.prefix(r) - self.prefix(l - 1)
    }
}

impl<T: Default + Copy + Add<Output = T> + PartialOrd> Fenwick<T> {
    /// Smallest `i` in `1..=n` with `prefix(i) >= target`, or `n + 1` if total < target (requires non-negative values).
    pub fn lower_bound(&self, target: T) -> usize {
        if self.n == 0 {
            return 1;
        }
        let mut pos = 0;
        let mut acc = T::default();
        let mut step = 1usize << (usize::BITS - 1 - self.n.leading_zeros());
        while step > 0 {
            let next = pos + step;
            if next <= self.n {
                let cand = acc + self.data[next];
                if cand < target {
                    pos = next;
                    acc = cand;
                }
            }
            step >>= 1;
        }
        pos + 1
    }
}

/// 1-indexed 2-BIT supporting range addition on `[l, r]` and prefix/range sums over `1..=n`.
/// Requires signed or modular `T` (difference updates negate values). O(log n) per operation.
#[derive(Clone, Debug)]
pub struct RangeFenwick<T> {
    pub n: usize,
    b1: Fenwick<T>,
    b2: Fenwick<T>,
}

impl<T: Default + Copy> RangeFenwick<T> {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            b1: Fenwick::new(n),
            b2: Fenwick::new(n),
        }
    }
}

impl<T> RangeFenwick<T>
where
    T: Default + Copy + AddAssign + Sub<Output = T> + Mul<Output = T> + TryFrom<usize>,
{
    /// Adds `x` to `a[i]` for all `i` in inclusive `l..=r` (no-op if `l > r`).
    pub fn range_add(&mut self, l: usize, r: usize, x: T) {
        if l > r {
            return;
        }
        assert!(l >= 1 && r <= self.n, "RangeFenwick::range_add out of bounds");
        let lm1 = T::try_from(l - 1).ok().unwrap();
        self.b1.add(l, x);
        self.b2.add(l, x * lm1);
        if r < self.n {
            let neg_x = T::default() - x;
            let rt = T::try_from(r).ok().unwrap();
            self.b1.add(r + 1, neg_x);
            self.b2.add(r + 1, neg_x * rt);
        }
    }

    /// Prefix sum over `1..=i` (returns `0` when `i == 0`).
    pub fn prefix_sum(&self, i: usize) -> T {
        assert!(i <= self.n, "RangeFenwick::prefix_sum index out of bounds");
        if i == 0 {
            return T::default();
        }
        T::try_from(i).ok().unwrap() * self.b1.prefix(i) - self.b2.prefix(i)
    }

    /// Sum over inclusive `[l, r]` (returns `0` when `l > r`).
    pub fn range_sum(&self, l: usize, r: usize) -> T {
        if l > r {
            return T::default();
        }
        assert!(l >= 1 && r <= self.n, "RangeFenwick::range_sum out of bounds");
        self.prefix_sum(r) - self.prefix_sum(l - 1)
    }
}

/// 1-indexed dense 2D Fenwick tree for point-add and subrectangle sums over `1..=n` x `1..=m`.
/// `range(r1, c1, r2, c2)` is inclusive `[r1, r2] x [c1, c2]`.
/// O(log n * log m) per operation, O(n * m) memory.
#[derive(Clone, Debug)]
pub struct Fenwick2D<T> {
    pub n: usize,
    pub m: usize,
    pub data: Vec<T>,
}

impl<T: Default + Copy> Fenwick2D<T> {
    pub fn new(n: usize, m: usize) -> Self {
        Self {
            n,
            m,
            data: vec![T::default(); (n + 1) * (m + 1)],
        }
    }
}

impl<T: Default + Copy + AddAssign> Fenwick2D<T> {
    /// Does `a[i][j] += x` (1-indexed).
    pub fn add(&mut self, mut i: usize, j: usize, x: T) {
        assert!(
            i >= 1 && i <= self.n && j >= 1 && j <= self.m,
            "Fenwick2D::add index out of bounds"
        );
        while i <= self.n {
            let mut j = j;
            while j <= self.m {
                self.data[i * (self.m + 1) + j] += x;
                j += j & j.wrapping_neg();
            }
            i += i & i.wrapping_neg();
        }
    }

    /// Sum over `a[1..=i][1..=j]` (returns `0` when `i == 0 || j == 0`).
    pub fn prefix(&self, mut i: usize, j: usize) -> T {
        assert!(i <= self.n && j <= self.m, "Fenwick2D::prefix index out of bounds");
        let mut res = T::default();
        while i > 0 {
            let mut j = j;
            while j > 0 {
                res += self.data[i * (self.m + 1) + j];
                j -= j & j.wrapping_neg();
            }
            i -= i & i.wrapping_neg();
        }
        res
    }
}

impl<T: Default + Copy + AddAssign + Add<Output = T> + Sub<Output = T>> Fenwick2D<T> {
    /// Sum over inclusive `[r1, r2] x [c1, c2]` (returns `0` when `r1 > r2 || c1 > c2`).
    pub fn range(&self, r1: usize, c1: usize, r2: usize, c2: usize) -> T {
        if r1 > r2 || c1 > c2 {
            return T::default();
        }
        assert!(
            r1 >= 1 && c1 >= 1 && r2 <= self.n && c2 <= self.m,
            "Fenwick2D::range out of bounds"
        );
        self.prefix(r2, c2) + self.prefix(r1 - 1, c1 - 1)
            - self.prefix(r1 - 1, c2)
            - self.prefix(r2, c1 - 1)
    }
}

/// Offline sparse 2D Fenwick tree over arbitrary 0-indexed `(i64, i64)` coordinates.
/// Every updated `(x, y)` must be registered via `reserve_point(x, y)` before `build()`.
/// `prefix(x, y)` sums `<= x, <= y`; `range(x1, y1, x2, y2)` sums inclusive `[x1, x2] x [y1, y2]`.
/// O(log^2 P) per operation, O(P log P) memory where `P` is the number of reserved points.
#[derive(Clone, Debug)]
pub struct CompressedFenwick2D<T> {
    pts: Vec<(i64, i64)>,
    xs: Vec<i64>,
    ys: Vec<Vec<i64>>,
    bits: Vec<Fenwick<T>>,
    built: bool,
}

impl<T: Default + Copy> Default for CompressedFenwick2D<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Default + Copy> CompressedFenwick2D<T> {
    pub fn new() -> Self {
        Self {
            pts: Vec::new(),
            xs: Vec::new(),
            ys: Vec::new(),
            bits: Vec::new(),
            built: false,
        }
    }

    /// Registers `(x, y)` so it can later be updated via `add(x, y, val)`. Must be called before `build()`.
    pub fn reserve_point(&mut self, x: i64, y: i64) {
        assert!(!self.built, "CompressedFenwick2D::reserve_point called after build()");
        self.pts.push((x, y));
    }

    /// Compresses all reserved coordinates and initializes internal BITs.
    pub fn build(&mut self) {
        assert!(!self.built, "CompressedFenwick2D::build() already called");
        let pts = std::mem::take(&mut self.pts);
        self.xs = pts.iter().map(|&(x, _)| x).collect();
        self.xs.sort_unstable();
        self.xs.dedup();

        let n = self.xs.len();
        self.ys = vec![Vec::new(); n + 1];
        for &(x, y) in &pts {
            let mut xi = self.xs.binary_search(&x).unwrap() + 1;
            while xi <= n {
                self.ys[xi].push(y);
                xi += xi & xi.wrapping_neg();
            }
        }

        self.bits = Vec::with_capacity(n + 1);
        self.bits.push(Fenwick::new(0));
        for i in 1..=n {
            self.ys[i].sort_unstable();
            self.ys[i].dedup();
            self.bits.push(Fenwick::new(self.ys[i].len()));
        }
        self.built = true;
    }
}

impl<T: Default + Copy + AddAssign> CompressedFenwick2D<T> {
    /// Does `a[x][y] += val` (`(x, y)` must have been reserved before `build()`).
    pub fn add(&mut self, x: i64, y: i64, val: T) {
        assert!(self.built, "CompressedFenwick2D::build() must be called first");
        let mut xi = self
            .xs
            .binary_search(&x)
            .expect("CompressedFenwick2D::add point not reserved")
            + 1;
        while xi <= self.xs.len() {
            let yi = self.ys[xi]
                .binary_search(&y)
                .expect("CompressedFenwick2D::add point not reserved")
                + 1;
            self.bits[xi].add(yi, val);
            xi += xi & xi.wrapping_neg();
        }
    }

    fn prefix_impl(&self, mut xi: usize, y: i64, inclusive_y: bool) -> T {
        let mut res = T::default();
        while xi > 0 {
            let yi = if inclusive_y {
                self.ys[xi].partition_point(|&v| v <= y)
            } else {
                self.ys[xi].partition_point(|&v| v < y)
            };
            if yi > 0 {
                res += self.bits[xi].prefix(yi);
            }
            xi -= xi & xi.wrapping_neg();
        }
        res
    }

    /// Sum over all reserved points with `px <= x` and `py <= y`.
    pub fn prefix(&self, x: i64, y: i64) -> T {
        assert!(self.built, "CompressedFenwick2D::build() must be called first");
        let xi = self.xs.partition_point(|&v| v <= x);
        self.prefix_impl(xi, y, true)
    }
}

impl<T: Default + Copy + AddAssign + Add<Output = T> + Sub<Output = T>> CompressedFenwick2D<T> {
    /// Sum over inclusive `[x1, x2] x [y1, y2]` (returns `0` when `x1 > x2 || y1 > y2`).
    pub fn range(&self, x1: i64, y1: i64, x2: i64, y2: i64) -> T {
        assert!(self.built, "CompressedFenwick2D::build() must be called first");
        if x1 > x2 || y1 > y2 {
            return T::default();
        }
        let x2_i = self.xs.partition_point(|&v| v <= x2);
        let x1_i = self.xs.partition_point(|&v| v < x1);
        self.prefix_impl(x2_i, y2, true)
            + self.prefix_impl(x1_i, y1, false)
            - self.prefix_impl(x1_i, y2, true)
            - self.prefix_impl(x2_i, y1, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn prefix_max_vs_brute() {
        let mut rng = StdRng::seed_from_u64(1);
        for _ in 0..100 {
            let n = rng.gen_range(1..30);
            let mut ft = PrefixMaxFenwick::new(n);
            let mut a = vec![0i64; n + 1];
            for _ in 0..80 {
                let i = rng.gen_range(1..=n);
                if rng.gen_bool(0.5) {
                    let x = rng.gen_range(-50..100);
                    ft.add(i, x);
                    a[i] = a[i].max(x);
                } else {
                    let expected = *a[1..=i].iter().max().unwrap();
                    assert_eq!(ft.max(i), expected.max(0));
                }
            }
            assert_eq!(ft.max(0), 0);
        }
    }

    #[test]
    fn prefix_max_2d_vs_brute() {
        let mut rng = StdRng::seed_from_u64(6);
        for _ in 0..100 {
            let (n, m) = (rng.gen_range(1..8), rng.gen_range(1..8));
            let mut ft = PrefixMaxFenwick2D::new(n, m);
            let mut a = vec![vec![i64::MIN; m + 1]; n + 1];
            for _ in 0..50 {
                let (i, j) = (rng.gen_range(1..=n), rng.gen_range(1..=m));
                if rng.gen_bool(0.5) {
                    let x = rng.gen_range(-100..100);
                    ft.add(i, j, x);
                    a[i][j] = a[i][j].max(x);
                } else {
                    let expected = (1..=i).flat_map(|r| a[r][1..=j].to_vec()).max().unwrap();
                    assert_eq!(ft.max(i, j), expected);
                }
            }
            assert_eq!(ft.max(0, m), i64::MIN);
        }
    }

    #[test]
    fn fenwick_vs_brute() {
        let mut rng = StdRng::seed_from_u64(11);
        for _ in 0..120 {
            let n = rng.gen_range(0..40);
            let mut ft = Fenwick::<i64>::new(n);
            let mut a = vec![0i64; n + 1];
            for _ in 0..120 {
                if n == 0 {
                    assert_eq!(ft.prefix(0), 0);
                    assert_eq!(ft.range(1, 0), 0);
                    assert_eq!(ft.lower_bound(0), 1);
                    assert_eq!(ft.lower_bound(5), 1);
                    continue;
                }
                match rng.gen_range(0..3) {
                    0 => {
                        let i = rng.gen_range(1..=n);
                        let x = rng.gen_range(-50..=50);
                        ft.add(i, x);
                        a[i] += x;
                    }
                    1 => {
                        let i = rng.gen_range(0..=n);
                        let expected: i64 = a[1..=i].iter().sum();
                        assert_eq!(ft.prefix(i), expected);
                    }
                    _ => {
                        let l = rng.gen_range(1..=n);
                        let r = rng.gen_range(1..=n);
                        let expected: i64 = if l > r { 0 } else { a[l..=r].iter().sum() };
                        assert_eq!(ft.range(l, r), expected);
                    }
                }
            }
        }
    }

    #[test]
    fn fenwick_lower_bound_vs_brute() {
        let mut rng = StdRng::seed_from_u64(22);
        for _ in 0..150 {
            let n = rng.gen_range(0..40);
            let mut ft = Fenwick::<u64>::new(n);
            let mut a = vec![0u64; n + 1];
            for _ in 0..100 {
                if n > 0 && rng.gen_bool(0.5) {
                    let i = rng.gen_range(1..=n);
                    let x = rng.gen_range(0..=15);
                    ft.add(i, x);
                    a[i] += x;
                } else {
                    let total: u64 = a[1..=n].iter().sum();
                    let target = if total == 0 {
                        rng.gen_range(0..=3)
                    } else {
                        rng.gen_range(0..=total + 5)
                    };
                    let mut pref = 0u64;
                    let mut expected = n + 1;
                    for i in 1..=n {
                        pref += a[i];
                        if pref >= target {
                            expected = i;
                            break;
                        }
                    }
                    assert_eq!(ft.lower_bound(target), expected);
                }
            }
        }
    }

    #[test]
    fn range_fenwick_vs_brute() {
        let mut rng = StdRng::seed_from_u64(33);
        for _ in 0..120 {
            let n = rng.gen_range(0..40);
            let mut ft = RangeFenwick::<i64>::new(n);
            let mut a = vec![0i64; n + 1];
            for _ in 0..120 {
                if n == 0 {
                    assert_eq!(ft.prefix_sum(0), 0);
                    assert_eq!(ft.range_sum(1, 0), 0);
                    ft.range_add(1, 0, 10);
                    continue;
                }
                match rng.gen_range(0..3) {
                    0 => {
                        let l = rng.gen_range(1..=n);
                        let r = rng.gen_range(1..=n);
                        let x = rng.gen_range(-50..=50);
                        ft.range_add(l, r, x);
                        if l <= r {
                            for v in &mut a[l..=r] {
                                *v += x;
                            }
                        }
                    }
                    1 => {
                        let i = rng.gen_range(0..=n);
                        let expected: i64 = a[1..=i].iter().sum();
                        assert_eq!(ft.prefix_sum(i), expected);
                    }
                    _ => {
                        let l = rng.gen_range(1..=n);
                        let r = rng.gen_range(1..=n);
                        let expected: i64 = if l > r { 0 } else { a[l..=r].iter().sum() };
                        assert_eq!(ft.range_sum(l, r), expected);
                    }
                }
            }
        }
    }

    #[test]
    fn fenwick_2d_vs_brute() {
        let mut rng = StdRng::seed_from_u64(44);
        for _ in 0..100 {
            let (n, m) = (rng.gen_range(1..12), rng.gen_range(1..12));
            let mut ft = Fenwick2D::<i64>::new(n, m);
            let mut a = vec![vec![0i64; m + 1]; n + 1];
            for _ in 0..100 {
                match rng.gen_range(0..3) {
                    0 => {
                        let (i, j) = (rng.gen_range(1..=n), rng.gen_range(1..=m));
                        let x = rng.gen_range(-50..=50);
                        ft.add(i, j, x);
                        a[i][j] += x;
                    }
                    1 => {
                        let (i, j) = (rng.gen_range(0..=n), rng.gen_range(0..=m));
                        let expected: i64 = (1..=i).flat_map(|r| a[r][1..=j].iter()).sum();
                        assert_eq!(ft.prefix(i, j), expected);
                    }
                    _ => {
                        let (r1, r2) = (rng.gen_range(1..=n), rng.gen_range(1..=n));
                        let (c1, c2) = (rng.gen_range(1..=m), rng.gen_range(1..=m));
                        let expected: i64 = if r1 > r2 || c1 > c2 {
                            0
                        } else {
                            (r1..=r2).flat_map(|r| a[r][c1..=c2].iter()).sum()
                        };
                        assert_eq!(ft.range(r1, c1, r2, c2), expected);
                    }
                }
            }
        }
    }

    #[test]
    fn compressed_fenwick_2d_vs_brute() {
        use std::collections::HashMap;
        let mut rng = StdRng::seed_from_u64(55);
        for _ in 0..100 {
            let p = rng.gen_range(0..40);
            let mut pts = Vec::with_capacity(p);
            let mut ft = CompressedFenwick2D::<i64>::new();
            for _ in 0..p {
                let x = rng.gen_range(-20..=20);
                let y = rng.gen_range(-20..=20);
                pts.push((x, y));
                ft.reserve_point(x, y);
            }
            ft.build();
            let mut map: HashMap<(i64, i64), i64> = HashMap::new();
            for _ in 0..120 {
                if !pts.is_empty() && rng.gen_bool(0.4) {
                    let (x, y) = pts[rng.gen_range(0..pts.len())];
                    let val = rng.gen_range(-50..=50);
                    ft.add(x, y, val);
                    *map.entry((x, y)).or_default() += val;
                } else if rng.gen_bool(0.5) {
                    let x = rng.gen_range(-25..=25);
                    let y = rng.gen_range(-25..=25);
                    let expected: i64 = map
                        .iter()
                        .filter(|&(&(px, py), _)| px <= x && py <= y)
                        .map(|(_, &v)| v)
                        .sum();
                    assert_eq!(ft.prefix(x, y), expected);
                } else {
                    let x1 = rng.gen_range(-25..=25);
                    let x2 = rng.gen_range(-25..=25);
                    let y1 = rng.gen_range(-25..=25);
                    let y2 = rng.gen_range(-25..=25);
                    let expected: i64 = if x1 > x2 || y1 > y2 {
                        0
                    } else {
                        map.iter()
                            .filter(|&(&(px, py), _)| (x1..=x2).contains(&px) && (y1..=y2).contains(&py))
                            .map(|(_, &v)| v)
                            .sum()
                    };
                    assert_eq!(ft.range(x1, y1, x2, y2), expected);
                }
            }
        }
    }
}
