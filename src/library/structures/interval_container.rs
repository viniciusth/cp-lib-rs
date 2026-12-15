use std::collections::BTreeMap;

/// Maintains a set of disjoint, non-adjacent half-open `[l, r)` intervals.
/// Adjacent intervals (`[a, b)` and `[b, c)`) are merged automatically; empty ranges (`l >= r`) are no-ops.
#[derive(Clone, Default, Debug, PartialEq, Eq)]
pub struct IntervalContainer {
    map: BTreeMap<i64, i64>,
    total_len: i64,
}

impl IntervalContainer {
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds the half-open interval `[l, r)`, merging any overlapping or touching intervals.
    pub fn add(&mut self, mut l: i64, mut r: i64) {
        if l >= r {
            return;
        }
        let l_orig = l;
        if let Some((&a, &b)) = self.map.range(..=l_orig).next_back() {
            if b >= l_orig {
                self.map.remove(&a);
                self.total_len -= b - a;
                l = l.min(a);
                r = r.max(b);
            }
        }
        while let Some((&k, &v)) = self.map.range(l..=r).next() {
            self.map.remove(&k);
            self.total_len -= v - k;
            r = r.max(v);
        }
        self.map.insert(l, r);
        self.total_len += r - l;
    }

    /// Removes the half-open interval `[l, r)` from the covered set.
    pub fn remove(&mut self, l: i64, r: i64) {
        if l >= r {
            return;
        }
        if let Some((&a, &b)) = self.map.range(..l).next_back() {
            if b > l {
                self.map.remove(&a);
                self.total_len -= b - a;
                self.map.insert(a, l);
                self.total_len += l - a;
                if b > r {
                    self.map.insert(r, b);
                    self.total_len += b - r;
                    return;
                }
            }
        }
        while let Some((&k, &v)) = self.map.range(l..r).next() {
            self.map.remove(&k);
            self.total_len -= v - k;
            if v > r {
                self.map.insert(r, v);
                self.total_len += v - r;
                break;
            }
        }
    }

    pub fn contains(&self, x: i64) -> bool {
        self.map
            .range(..=x)
            .next_back()
            .is_some_and(|(_, &r)| x < r)
    }

    pub fn total_len(&self) -> i64 {
        self.total_len
    }

    pub fn intervals(&self) -> impl Iterator<Item = (i64, i64)> + '_ {
        self.map.iter().map(|(&l, &r)| (l, r))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn random_vs_bool_array() {
        let mut seed = 0xdead_beef_1234_5678u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };

        const OFF: i64 = 50;
        const N: usize = 101;
        for _ in 0..50 {
            let mut ic = IntervalContainer::new();
            let mut covered = [false; N];

            for _ in 0..200 {
                let l = (next() % (N as u64 + 1)) as i64 - OFF;
                let r = (next() % (N as u64 + 1)) as i64 - OFF;
                if next() % 2 == 0 {
                    ic.add(l, r);
                    if l < r {
                        for x in l..r {
                            covered[(x + OFF) as usize] = true;
                        }
                    }
                } else {
                    ic.remove(l, r);
                    if l < r {
                        for x in l..r {
                            covered[(x + OFF) as usize] = false;
                        }
                    }
                }

                let expected_len = covered.iter().filter(|&&b| b).count() as i64;
                assert_eq!(ic.total_len(), expected_len);

                let ivs: Vec<(i64, i64)> = ic.intervals().collect();
                for w in ivs.windows(2) {
                    assert!(w[0].0 < w[0].1);
                    assert!(w[0].1 < w[1].0);
                }
                if let Some(&(l0, r0)) = ivs.first() {
                    assert!(l0 < r0);
                }

                for i in 0..N {
                    let x = i as i64 - OFF;
                    assert_eq!(ic.contains(x), covered[i]);
                }
            }
        }
    }
}
