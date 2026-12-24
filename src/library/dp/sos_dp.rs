use std::ops::{AddAssign, SubAssign};

/// In-place forward Sum over Subsets transform: `a'[mask] = sum_{sub & mask == sub} a[sub]`.
/// Requires `a.len().is_power_of_two()`; `O(n log n)` time, `O(1)` extra space.
pub fn sos_subset_forward<T: Copy + AddAssign>(a: &mut [T]) {
    let n = a.len();
    assert!(
        n.is_power_of_two(),
        "SOS DP slice length must be a power of two, got {n}"
    );
    let mut bit = 1;
    while bit < n {
        for base in (0..n).step_by(bit << 1) {
            for off in 0..bit {
                let val = a[base + off];
                a[base + bit + off] += val;
            }
        }
        bit <<= 1;
    }
}

/// In-place inverse of [`sos_subset_forward`].
/// Requires `a.len().is_power_of_two()`; `O(n log n)` time, `O(1)` extra space.
pub fn sos_subset_inverse<T: Copy + SubAssign>(a: &mut [T]) {
    let n = a.len();
    assert!(
        n.is_power_of_two(),
        "SOS DP slice length must be a power of two, got {n}"
    );
    let mut bit = 1;
    while bit < n {
        for base in (0..n).step_by(bit << 1) {
            for off in 0..bit {
                let val = a[base + off];
                a[base + bit + off] -= val;
            }
        }
        bit <<= 1;
    }
}

/// In-place forward Sum over Supersets transform: `a'[mask] = sum_{sup & mask == mask} a[sup]`.
/// Requires `a.len().is_power_of_two()`; `O(n log n)` time, `O(1)` extra space.
pub fn sos_superset_forward<T: Copy + AddAssign>(a: &mut [T]) {
    let n = a.len();
    assert!(
        n.is_power_of_two(),
        "SOS DP slice length must be a power of two, got {n}"
    );
    let mut bit = 1;
    while bit < n {
        for base in (0..n).step_by(bit << 1) {
            for off in 0..bit {
                let val = a[base + bit + off];
                a[base + off] += val;
            }
        }
        bit <<= 1;
    }
}

/// In-place inverse of [`sos_superset_forward`].
/// Requires `a.len().is_power_of_two()`; `O(n log n)` time, `O(1)` extra space.
pub fn sos_superset_inverse<T: Copy + SubAssign>(a: &mut [T]) {
    let n = a.len();
    assert!(
        n.is_power_of_two(),
        "SOS DP slice length must be a power of two, got {n}"
    );
    let mut bit = 1;
    while bit < n {
        for base in (0..n).step_by(bit << 1) {
            for off in 0..bit {
                let val = a[base + bit + off];
                a[base + off] -= val;
            }
        }
        bit <<= 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_subset(a: &[i64]) -> Vec<i64> {
        let n = a.len();
        (0..n)
            .map(|mask| {
                (0..n)
                    .filter(|&sub| (sub & mask) == sub)
                    .map(|sub| a[sub])
                    .sum()
            })
            .collect()
    }

    fn brute_superset(a: &[i64]) -> Vec<i64> {
        let n = a.len();
        (0..n)
            .map(|mask| {
                (0..n)
                    .filter(|&sup| (sup & mask) == mask)
                    .map(|sup| a[sup])
                    .sum()
            })
            .collect()
    }

    #[test]
    fn unit_sos_dp() {
        let orig = vec![1i64, 2, 3, 4, 5, 6, 7, 8];
        let mut sub = orig.clone();
        sos_subset_forward(&mut sub);
        assert_eq!(sub, brute_subset(&orig));
        sos_subset_inverse(&mut sub);
        assert_eq!(sub, orig);

        let mut sup = orig.clone();
        sos_superset_forward(&mut sup);
        assert_eq!(sup, brute_superset(&orig));
        sos_superset_inverse(&mut sup);
        assert_eq!(sup, orig);

        let mut single = vec![42i64];
        sos_subset_forward(&mut single);
        assert_eq!(single, vec![42]);
        sos_superset_inverse(&mut single);
        assert_eq!(single, vec![42]);
    }

    #[test]
    fn random_sos_vs_brute() {
        let mut rng = StdRng::seed_from_u64(404);
        for bits in 0..=8 {
            let n = 1usize << bits;
            for _ in 0..30 {
                let orig: Vec<i64> = (0..n).map(|_| rng.gen_range(-1000..=1000)).collect();
                let mut a = orig.clone();
                sos_subset_forward(&mut a);
                assert_eq!(a, brute_subset(&orig));
                sos_subset_inverse(&mut a);
                assert_eq!(a, orig);

                sos_superset_forward(&mut a);
                assert_eq!(a, brute_superset(&orig));
                sos_superset_inverse(&mut a);
                assert_eq!(a, orig);
            }
        }
    }
}
