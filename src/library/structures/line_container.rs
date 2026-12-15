use std::collections::BTreeMap;
use std::ops::Bound::{Excluded, Unbounded};

/// Dynamic Convex Hull Trick supporting arbitrary-order line insertions and max queries at integer `x`.
/// Maintains the upper envelope of `y = m * x + b` with `i128` intersection arithmetic (KACTL model).
/// `query_max(x)` panics if empty. For min queries, insert `(-m, -b)` and negate the returned value.
#[derive(Clone, Default, Debug)]
pub struct LineContainer {
    by_slope: BTreeMap<i64, (i64, i128)>,
    by_p: BTreeMap<i128, (i64, i64)>,
}

impl LineContainer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_empty(&self) -> bool {
        self.by_slope.is_empty()
    }

    pub fn len(&self) -> usize {
        self.by_slope.len()
    }

    /// Floored intersection x-coordinate where line 2 overtakes line 1 (`m1 < m2`).
    fn isect(m1: i64, b1: i64, m2: i64, b2: i64) -> i128 {
        ((b1 as i128) - (b2 as i128)).div_euclid((m2 as i128) - (m1 as i128))
    }

    /// Inserts the line `y = m * x + b`.
    pub fn add_line(&mut self, m: i64, b: i64) {
        if let Some(&(old_b, old_p)) = self.by_slope.get(&m) {
            if b <= old_b {
                return;
            }
            self.by_slope.remove(&m);
            self.by_p.remove(&old_p);
        }

        while let Some((&m1, &(b1, p1))) = self.by_slope.range((Excluded(m), Unbounded)).next() {
            if Self::isect(m, b, m1, b1) >= p1 {
                self.by_slope.remove(&m1);
                self.by_p.remove(&p1);
            } else {
                break;
            }
        }

        let p_m = match self.by_slope.range((Excluded(m), Unbounded)).next() {
            Some((&m1, &(b1, _))) => Self::isect(m, b, m1, b1),
            None => i128::MAX,
        };

        let Some((&mx, &(bx, old_px))) = self.by_slope.range(..m).next_back() else {
            self.by_slope.insert(m, (b, p_m));
            self.by_p.insert(p_m, (m, b));
            return;
        };

        self.by_p.remove(&old_px);
        let px = Self::isect(mx, bx, m, b);
        let (mut cur_m, mut cur_b, mut cur_p) = if px >= p_m {
            let new_px = match self.by_slope.range((Excluded(mx), Unbounded)).next() {
                Some((&mz, &(bz, _))) => Self::isect(mx, bx, mz, bz),
                None => i128::MAX,
            };
            (mx, bx, new_px)
        } else {
            self.by_slope.insert(m, (b, p_m));
            self.by_p.insert(p_m, (m, b));
            (mx, bx, px)
        };

        loop {
            let Some((&m_prev, &(b_prev, p_prev))) = self.by_slope.range(..cur_m).next_back()
            else {
                break;
            };
            if p_prev >= cur_p {
                self.by_slope.remove(&cur_m);
                self.by_p.remove(&p_prev);
                cur_m = m_prev;
                cur_b = b_prev;
                cur_p = match self.by_slope.range((Excluded(cur_m), Unbounded)).next() {
                    Some((&m_next, &(b_next, _))) => Self::isect(cur_m, cur_b, m_next, b_next),
                    None => i128::MAX,
                };
            } else {
                break;
            }
        }

        self.by_slope.insert(cur_m, (cur_b, cur_p));
        self.by_p.insert(cur_p, (cur_m, cur_b));
    }

    /// Returns `max(m * x + b)` over all inserted lines. Panics if empty.
    pub fn query_max(&self, x: i64) -> i64 {
        assert!(!self.by_p.is_empty(), "LineContainer is empty");
        let (_, &(m, b)) = self.by_p.range((x as i128)..).next().unwrap();
        ((m as i128) * (x as i128) + (b as i128)) as i64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next_u64(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn range(&mut self, lo: i64, hi: i64) -> i64 {
            let span = (hi as i128 - lo as i128 + 1) as u64;
            (lo as i128 + (self.next_u64() % span) as i128) as i64
        }
    }

    #[test]
    fn random_vs_brute() {
        let mut rng = Rng(0x1234_5678_9abc_def0);
        for _ in 0..80 {
            let mut lc = LineContainer::new();
            let mut lines: Vec<(i64, i64)> = Vec::new();
            for _ in 0..100 {
                if lines.is_empty() || rng.next_u64() % 2 == 0 {
                    let m = rng.range(-50, 50);
                    let b = rng.range(-500, 500);
                    lc.add_line(m, b);
                    lines.push((m, b));
                } else {
                    let x = rng.range(-60, 60);
                    let expected = lines
                        .iter()
                        .map(|&(m, b)| (m as i128) * (x as i128) + (b as i128))
                        .max()
                        .unwrap() as i64;
                    assert_eq!(lc.query_max(x), expected);
                }
                assert_eq!(lc.by_slope.len(), lc.by_p.len());
            }
        }
    }

    #[test]
    fn large_values_and_min_trick() {
        let mut rng = Rng(0xfeed_face_cafe_beef);
        let mut lc_min = LineContainer::new();
        let mut lines = Vec::new();
        for _ in 0..200 {
            let m = rng.range(-1_000_000_000, 1_000_000_000);
            let b = rng.range(-1_000_000_000_000, 1_000_000_000_000);
            lc_min.add_line(-m, -b);
            lines.push((m, b));
        }
        for _ in 0..200 {
            let x = rng.range(-1_000_000_000, 1_000_000_000);
            let expected_min = lines
                .iter()
                .map(|&(m, b)| (m as i128) * (x as i128) + (b as i128))
                .min()
                .unwrap();
            assert_eq!(-lc_min.query_max(x) as i128, expected_min);
        }
    }

    #[test]
    #[should_panic]
    fn empty_panics() {
        let lc = LineContainer::new();
        lc.query_max(0);
    }
}
