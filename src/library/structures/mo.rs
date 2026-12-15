/// Computes the 21-bit Hilbert curve index for 0-indexed coordinates `x, y < 2^21` (covering `n <= 10^6`).
pub fn hilbert_order(mut x: u32, mut y: u32) -> u64 {
    const POW: u32 = 21;
    let mut d: u64 = 0;
    let mut s = 1u32 << (POW - 1);
    while s > 0 {
        let rx = u32::from((x & s) != 0);
        let ry = u32::from((y & s) != 0);
        d += (s as u64) * (s as u64) * (((3 * rx) ^ ry) as u64);
        if ry == 0 {
            if rx == 1 {
                x ^= s - 1;
                y ^= s - 1;
            }
            std::mem::swap(&mut x, &mut y);
        }
        s >>= 1;
    }
    d
}

/// Sorts Mo's algorithm queries `(l, r, id)` in-place by Hilbert curve order (`l, r < 2^21`).
pub fn mo_sort(queries: &mut [(usize, usize, usize)]) {
    queries.sort_by_key(|&(l, r, _)| hilbert_order(l as u32, r as u32));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hilbert_order_pow(mut x: u32, mut y: u32, pow: u32) -> u64 {
        let mut d: u64 = 0;
        let mut s = 1u32 << (pow - 1);
        while s > 0 {
            let rx = u32::from((x & s) != 0);
            let ry = u32::from((y & s) != 0);
            d += (s as u64) * (s as u64) * (((3 * rx) ^ ry) as u64);
            if ry == 0 {
                if rx == 1 {
                    x ^= s - 1;
                    y ^= s - 1;
                }
                std::mem::swap(&mut x, &mut y);
            }
            s >>= 1;
        }
        d
    }

    #[test]
    fn hilbert_curve_bijection_and_adjacency() {
        for pow in 1..=4 {
            let n = 1u32 << pow;
            let mut pts = vec![(0u32, 0u32); (n * n) as usize];
            let mut seen = vec![false; (n * n) as usize];
            for x in 0..n {
                for y in 0..n {
                    let d = hilbert_order_pow(x, y, pow) as usize;
                    assert!(!seen[d]);
                    seen[d] = true;
                    pts[d] = (x, y);
                }
            }
            for w in pts.windows(2) {
                let dx = w[0].0.abs_diff(w[1].0);
                let dy = w[0].1.abs_diff(w[1].1);
                assert_eq!(dx + dy, 1);
            }
        }
    }

    #[test]
    fn mo_sort_preserves_elements_and_improves_tour() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let n = 100_000usize;
        let mut queries = Vec::with_capacity(500);
        for id in 0..500 {
            let a = (next() as usize) % n;
            let b = (next() as usize) % n;
            queries.push((a.min(b), a.max(b), id));
        }
        let orig_dist: usize = queries
            .windows(2)
            .map(|w| w[0].0.abs_diff(w[1].0) + w[0].1.abs_diff(w[1].1))
            .sum();

        let mut sorted = queries.clone();
        mo_sort(&mut sorted);

        let sorted_dist: usize = sorted
            .windows(2)
            .map(|w| w[0].0.abs_diff(w[1].0) + w[0].1.abs_diff(w[1].1))
            .sum();
        assert!(sorted_dist < orig_dist / 5);

        let mut ids_orig: Vec<usize> = queries.iter().map(|q| q.2).collect();
        let mut ids_sorted: Vec<usize> = sorted.iter().map(|q| q.2).collect();
        ids_orig.sort_unstable();
        ids_sorted.sort_unstable();
        assert_eq!(ids_orig, ids_sorted);
        assert!(sorted
            .windows(2)
            .all(|w| hilbert_order(w[0].0 as u32, w[0].1 as u32)
                <= hilbert_order(w[1].0 as u32, w[1].1 as u32)));
    }
}
