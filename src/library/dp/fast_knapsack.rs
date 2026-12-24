use crate::library::structures::bitset::BitSet;

/// Pisinger's balanced subset sum (KACTL): returns the maximum reachable sum `<= target` from `weights`.
/// Runs in `O(n * max_w)` time and `O(max_w)` space, where `max_w = max(w <= target)`.
pub fn fast_knapsack(weights: &[usize], target: usize) -> usize {
    let w: Vec<usize> = weights
        .iter()
        .copied()
        .filter(|&x| x > 0 && x <= target)
        .collect();
    if w.is_empty() {
        return 0;
    }

    let mut a = 0usize;
    let mut b = 0usize;
    while b < w.len() && a + w[b] <= target {
        a += w[b];
        b += 1;
    }
    if b == w.len() || a == target {
        return a;
    }

    let m = *w.iter().max().unwrap();
    let mut v = vec![-1i32; 2 * m + 1];
    let mut prev = vec![-1i32; 2 * m + 1];
    v[a + m - target] = b as i32;

    for &wi in &w[b..] {
        prev.copy_from_slice(&v);
        for s in (0..=m).rev() {
            if v[s] >= 0 {
                v[s + wi] = v[s + wi].max(v[s]);
            }
        }
        for s in (m + 1..=2 * m).rev() {
            let old = prev[s].max(0) as usize;
            let cur = v[s].max(0) as usize;
            for j in old..cur {
                let ns = s - w[j];
                v[ns] = v[ns].max(j as i32);
            }
        }
    }

    for s in (0..=m).rev() {
        if v[s] >= 0 {
            return target - m + s;
        }
    }
    a
}

/// Bitset subset sum: returns the maximum reachable sum `<= target` from `weights`.
/// Runs in `O(n * target / 64)` time and `O(target / 64)` space using [`BitSet`].
pub fn subset_sum_bitset(weights: &[usize], target: usize) -> usize {
    let mut dp = BitSet::new(target + 1);
    dp.set(0);
    for &w in weights {
        if w > 0 && w <= target {
            let shifted = dp.shl(w);
            dp.or_assign(&shifted);
        }
    }
    for s in (0..=target).rev() {
        if dp.get(s) {
            return s;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_subset_sum(weights: &[usize], target: usize) -> usize {
        let n = weights.len();
        let mut best = 0;
        for mask in 0..(1usize << n) {
            let mut sum = 0usize;
            for (i, &w) in weights.iter().enumerate() {
                if (mask >> i) & 1 != 0 {
                    sum += w;
                }
            }
            if sum <= target {
                best = best.max(sum);
            }
        }
        best
    }

    #[test]
    fn unit_fast_knapsack() {
        assert_eq!(fast_knapsack(&[], 10), 0);
        assert_eq!(fast_knapsack(&[5, 7], 0), 0);
        assert_eq!(fast_knapsack(&[5, 7], 3), 0);
        assert_eq!(fast_knapsack(&[0, 3, 3, 3], 5), 3);
        assert_eq!(fast_knapsack(&[1, 4, 8], 10), 9);
        assert_eq!(subset_sum_bitset(&[1, 4, 8], 10), 9);
    }

    #[test]
    fn random_fast_knapsack_vs_brute_and_bitset() {
        let mut rng = StdRng::seed_from_u64(505);
        for _ in 0..300 {
            let n = rng.gen_range(0..=14);
            let target = rng.gen_range(0..=80);
            let weights: Vec<usize> = (0..n).map(|_| rng.gen_range(0..=40)).collect();
            let expected = brute_subset_sum(&weights, target);
            assert_eq!(fast_knapsack(&weights, target), expected);
            assert_eq!(subset_sum_bitset(&weights, target), expected);
        }

        // Larger instances comparing Pisinger against BitSet.
        for _ in 0..100 {
            let n = rng.gen_range(10..=60);
            let target = rng.gen_range(50..=500);
            let weights: Vec<usize> = (0..n).map(|_| rng.gen_range(1..=60)).collect();
            assert_eq!(
                fast_knapsack(&weights, target),
                subset_sum_bitset(&weights, target)
            );
        }
    }
}
