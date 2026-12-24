/// Coordinate compression returning `(sorted_unique_vals, compressed_indices)` (0-indexed).
/// Satisfies `vals[idx[i]] == a[i]` for all `i`; `O(n log n)` time, `O(n)` space.
pub fn compress<T: Ord + Clone>(a: &[T]) -> (Vec<T>, Vec<usize>) {
    let mut vals = a.to_vec();
    vals.sort();
    vals.dedup();
    let idx = a.iter().map(|x| vals.binary_search(x).unwrap()).collect();
    (vals, idx)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_compress() {
        assert_eq!(
            compress::<i32>(&[]),
            (Vec::<i32>::new(), Vec::<usize>::new())
        );
        assert_eq!(compress(&[5, 5, 5]), (vec![5], vec![0, 0, 0]));
        assert_eq!(
            compress(&[30, 10, 20, 10]),
            (vec![10, 20, 30], vec![2, 0, 1, 0])
        );
    }

    #[test]
    fn random_compress() {
        let mut rng = StdRng::seed_from_u64(606);
        for _ in 0..300 {
            let n = rng.gen_range(0..=80);
            let max_v = rng.gen_range(1..=30);
            let a: Vec<i32> = (0..n).map(|_| rng.gen_range(-max_v..=max_v)).collect();
            let (vals, idx) = compress(&a);
            assert_eq!(idx.len(), n);
            assert!(vals.windows(2).all(|w| w[0] < w[1]));
            for i in 0..n {
                assert_eq!(vals[idx[i]], a[i]);
            }
            for i in 0..n {
                for j in 0..n {
                    assert_eq!(idx[i].cmp(&idx[j]), a[i].cmp(&a[j]));
                }
            }
        }
    }
}
