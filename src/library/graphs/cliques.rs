/// Enumerates all maximal cliques of a 0-indexed simple undirected graph (`n <= 64`)
/// represented by adjacency bitmasks `adj_mask`, passing each clique bitmask to `f`.
/// Uses Bron-Kerbosch with pivoting. O(3^(n/3)) worst-case.
pub fn maximal_cliques(adj_mask: &[u64], f: &mut impl FnMut(u64)) {
    let n = adj_mask.len();
    assert!(n <= 64);
    let all = if n == 0 { 0 } else { u64::MAX >> (64 - n) };
    let mut g = [0u64; 64];
    for i in 0..n {
        g[i] = adj_mask[i] & all & !(1u64 << i);
    }

    fn bk(r: u64, mut p: u64, mut x: u64, g: &[u64; 64], f: &mut impl FnMut(u64)) {
        if p == 0 && x == 0 {
            f(r);
            return;
        }
        let mut px = p | x;
        let mut pivot = px.trailing_zeros() as usize;
        let mut best = (p & g[pivot]).count_ones();
        px &= px - 1;
        while px != 0 {
            let u = px.trailing_zeros() as usize;
            let c = (p & g[u]).count_ones();
            if c > best {
                best = c;
                pivot = u;
            }
            px &= px - 1;
        }
        let mut cand = p & !g[pivot];
        while cand != 0 {
            let v = cand.trailing_zeros() as usize;
            let bit = 1u64 << v;
            bk(r | bit, p & g[v], x & g[v], g, f);
            p &= !bit;
            x |= bit;
            cand &= !bit;
        }
    }

    bk(0, all, 0, &g, f);
}

/// Returns a maximum-size clique bitmask of a 0-indexed simple undirected graph (`n <= 64`).
pub fn max_clique(adj_mask: &[u64]) -> u64 {
    let mut best = 0u64;
    maximal_cliques(adj_mask, &mut |c| {
        if c.count_ones() > best.count_ones() {
            best = c;
        }
    });
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn small_and_n64() {
        // Triangle {0,1,2} + edge 2-3 + isolated 4
        let g = vec![0b00110, 0b00101, 0b01011, 0b00100, 0b00000];
        let mut cliques = Vec::new();
        maximal_cliques(&g, &mut |c| cliques.push(c));
        cliques.sort();
        assert_eq!(cliques, vec![0b00111, 0b01100, 0b10000]);
        assert_eq!(max_clique(&g), 0b00111);

        assert_eq!(max_clique(&[]), 0);
        let k64 = vec![u64::MAX; 64];
        assert_eq!(max_clique(&k64), u64::MAX);
    }

    #[test]
    fn random_vs_bruteforce() {
        let mut rng = StdRng::seed_from_u64(111);
        for _ in 0..300 {
            let n = rng.gen_range(1..12);
            let mut adj = vec![0u64; n];
            for u in 0..n {
                for v in u + 1..n {
                    if rng.gen_bool(0.5) {
                        adj[u] |= 1 << v;
                        adj[v] |= 1 << u;
                    }
                }
            }
            let mut expected = Vec::new();
            for mask in 0..(1u64 << n) {
                let mut is_clique = true;
                for u in 0..n {
                    if (mask >> u) & 1 == 1 && (adj[u] & mask) != (mask & !(1u64 << u)) {
                        is_clique = false;
                        break;
                    }
                }
                if !is_clique {
                    continue;
                }
                let is_maximal = !(0..n).any(|v| (mask >> v) & 1 == 0 && (adj[v] & mask) == mask);
                if is_maximal {
                    expected.push(mask);
                }
            }
            expected.sort();

            let mut got = Vec::new();
            maximal_cliques(&adj, &mut |c| got.push(c));
            got.sort();
            assert_eq!(got, expected);

            let mc = max_clique(&adj);
            assert!(expected.contains(&mc));
            let max_sz = expected.iter().map(|c| c.count_ones()).max().unwrap_or(0);
            assert_eq!(mc.count_ones(), max_sz);
        }
    }
}
