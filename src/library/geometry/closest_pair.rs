use crate::library::geometry::point::Point;

#[inline]
fn dist2_i128(a: Point<i64>, b: Point<i64>) -> i128 {
    let dx = a.x as i128 - b.x as i128;
    let dy = a.y as i128 - b.y as i128;
    dx * dx + dy * dy
}

fn rec(
    p: &mut [Point<i64>],
    buf: &mut Vec<Point<i64>>,
    strip: &mut Vec<Point<i64>>,
) -> (i128, Point<i64>, Point<i64>) {
    let n = p.len();
    if n <= 3 {
        let mut best = (i128::MAX, p[0], p[0]);
        for i in 0..n {
            for j in (i + 1)..n {
                let d = dist2_i128(p[i], p[j]);
                if d < best.0 {
                    best = (d, p[i], p[j]);
                }
            }
        }
        p.sort_by_key(|q| (q.y, q.x));
        return best;
    }

    let m = n / 2;
    let mid_x = p[m].x;
    let bl = rec(&mut p[..m], buf, strip);
    let br = rec(&mut p[m..], buf, strip);
    let mut best = if bl.0 <= br.0 { bl } else { br };

    buf.clear();
    let (left, right) = p.split_at(m);
    let (mut i, mut j) = (0, 0);
    while i < left.len() && j < right.len() {
        if (left[i].y, left[i].x) <= (right[j].y, right[j].x) {
            buf.push(left[i]);
            i += 1;
        } else {
            buf.push(right[j]);
            j += 1;
        }
    }
    buf.extend_from_slice(&left[i..]);
    buf.extend_from_slice(&right[j..]);
    p.copy_from_slice(buf);

    strip.clear();
    for &q in p.iter() {
        let dx = q.x as i128 - mid_x as i128;
        if dx * dx < best.0 {
            strip.push(q);
        }
    }

    for i in 0..strip.len() {
        for j in (i + 1)..strip.len() {
            let dy = strip[j].y as i128 - strip[i].y as i128;
            if dy * dy >= best.0 {
                break;
            }
            let d = dist2_i128(strip[i], strip[j]);
            if d < best.0 {
                best = (d, strip[i], strip[j]);
            }
        }
    }
    best
}

/// Closest pair of points by squared Euclidean distance in `O(n log n)` divide-and-conquer.
/// Returns `None` if `pts.len() < 2`, else `Some((min_dist2, p, q))`; assumes `min_dist2` fits in `i64` (`|coords| <= ~2e9`).
pub fn closest_pair(pts: &[Point<i64>]) -> Option<(i64, Point<i64>, Point<i64>)> {
    if pts.len() < 2 {
        return None;
    }
    let mut sorted = pts.to_vec();
    sorted.sort_by_key(|p| (p.x, p.y));
    for w in sorted.windows(2) {
        if w[0] == w[1] {
            return Some((0, w[0], w[1]));
        }
    }
    let mut buf = Vec::with_capacity(sorted.len());
    let mut strip = Vec::with_capacity(sorted.len());
    let (d2, p, q) = rec(&mut sorted, &mut buf, &mut strip);
    Some((d2 as i64, p, q))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_closest_pair() {
        assert_eq!(closest_pair(&[]), None);
        assert_eq!(closest_pair(&[Point::new(1, 2)]), None);
        let pts = vec![
            Point::new(0, 0),
            Point::new(3, 4),
            Point::new(1, 1),
            Point::new(10, 10),
        ];
        let (d2, p, q) = closest_pair(&pts).unwrap();
        assert_eq!(d2, 2);
        assert_eq!(p.dist2(&q), 2);
    }

    #[test]
    fn random_closest_pair_vs_brute() {
        let mut rng = StdRng::seed_from_u64(1337);
        for _ in 0..100 {
            let n = rng.gen_range(2..=60);
            let pts: Vec<_> = (0..n)
                .map(|_| Point::new(rng.gen_range(-100..=100), rng.gen_range(-100..=100)))
                .collect();
            let (d2, p, q) = closest_pair(&pts).unwrap();
            let mut brute = i128::MAX;
            for i in 0..n {
                for j in (i + 1)..n {
                    brute = brute.min(dist2_i128(pts[i], pts[j]));
                }
            }
            assert_eq!(d2 as i128, brute);
            assert_eq!(dist2_i128(p, q), brute);
            assert!(pts.contains(&p) && pts.contains(&q));
        }
    }
}
