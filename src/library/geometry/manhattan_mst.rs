use std::collections::BTreeMap;

use crate::library::geometry::point::Point;

/// Generates `<= 4n` candidate undirected edges `(dist, u, v)` guaranteed to contain a Manhattan MST in `O(n log n)`.
/// Sweeps 4 rotated/reflected octants; assumes coordinates and Manhattan distances fit in `i64` (`|coords| <= 2e18`).
pub fn manhattan_mst(pts: &[Point<i64>]) -> Vec<(i64, usize, usize)> {
    let n = pts.len();
    if n <= 1 {
        return vec![];
    }
    let mut ps = pts.to_vec();
    let mut id: Vec<usize> = (0..n).collect();
    let mut edges = Vec::with_capacity(4 * n);

    for k in 0..4 {
        id.sort_by(|&i, &j| {
            (ps[i].x as i128 + ps[i].y as i128)
                .cmp(&(ps[j].x as i128 + ps[j].y as i128))
                .then_with(|| ps[i].x.cmp(&ps[j].x))
        });

        let mut sweep: BTreeMap<i64, usize> = BTreeMap::new();
        for &i in &id {
            let mut to_remove = Vec::new();
            for (&neg_y, &j) in sweep.range(-ps[i].y..) {
                let d = ps[i] - ps[j];
                if d.y > d.x {
                    break;
                }
                let dist = (d.x as i128 + d.y as i128) as i64;
                edges.push((dist, i, j));
                to_remove.push(neg_y);
            }
            for key in to_remove {
                sweep.remove(&key);
            }
            sweep.insert(-ps[i].y, i);
        }

        for p in &mut ps {
            if k & 1 == 1 {
                p.x = -p.x;
            } else {
                std::mem::swap(&mut p.x, &mut p.y);
            }
        }
    }
    edges
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn kruskal_mst(n: usize, mut edges: Vec<(i64, usize, usize)>) -> i64 {
        edges.sort_by_key(|e| e.0);
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        let mut total = 0;
        let mut cnt = 0;
        for (w, u, v) in edges {
            let ru = find(&mut parent, u);
            let rv = find(&mut parent, v);
            if ru != rv {
                parent[ru] = rv;
                total += w;
                cnt += 1;
                if cnt + 1 == n {
                    break;
                }
            }
        }
        assert!(n <= 1 || cnt + 1 == n);
        total
    }

    #[test]
    fn unit_manhattan_mst() {
        assert!(manhattan_mst(&[]).is_empty());
        assert!(manhattan_mst(&[Point::new(5, 5)]).is_empty());
        let pts = vec![
            Point::new(0, 0),
            Point::new(1, 2),
            Point::new(3, 1),
            Point::new(2, 4),
        ];
        let edges = manhattan_mst(&pts);
        assert!(edges.len() <= 4 * pts.len());
        assert_eq!(kruskal_mst(pts.len(), edges), 9);
    }

    #[test]
    fn random_manhattan_mst_vs_complete_graph() {
        let mut rng = StdRng::seed_from_u64(55555);
        for _ in 0..80 {
            let n = rng.gen_range(2..=40);
            let pts: Vec<_> = (0..n)
                .map(|_| Point::new(rng.gen_range(-100..=100), rng.gen_range(-100..=100)))
                .collect();
            let cand = manhattan_mst(&pts);
            assert!(cand.len() <= 4 * n);
            let got = kruskal_mst(n, cand);

            let mut all = Vec::with_capacity(n * (n - 1) / 2);
            for i in 0..n {
                for j in (i + 1)..n {
                    all.push((pts[i].manhattan(&pts[j]), i, j));
                }
            }
            let expected = kruskal_mst(n, all);
            assert_eq!(got, expected);
        }
    }
}
