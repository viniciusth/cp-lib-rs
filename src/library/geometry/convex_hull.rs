use std::cmp::Ordering;

use crate::library::geometry::line::{on_segment, polar_cmp};
use crate::library::geometry::point::{partial_cmp, Orientation, Point, PointType};

#[inline]
fn cross_i128(a: Point<i64>, b: Point<i64>, c: Point<i64>) -> i128 {
    (b.x as i128 - a.x as i128) * (c.y as i128 - a.y as i128)
        - (b.y as i128 - a.y as i128) * (c.x as i128 - a.x as i128)
}

#[inline]
fn dot_i128(a: Point<i64>, b: Point<i64>) -> i128 {
    a.x as i128 * b.x as i128 + a.y as i128 * b.y as i128
}

#[inline]
fn dist2_i128(a: Point<i64>, b: Point<i64>) -> i128 {
    let dx = a.x as i128 - b.x as i128;
    let dy = a.y as i128 - b.y as i128;
    dx * dx + dy * dy
}

fn cyclic_argmax<F: Fn(usize, usize) -> Ordering>(n: usize, cmp: F) -> usize {
    let up = |i: usize| cmp((i + 1) % n, i) == Ordering::Greater;
    let is_max = |i: usize| {
        cmp((i + 1) % n, i) != Ordering::Greater
            && cmp(i, (i + n - 1) % n) == Ordering::Greater
    };
    if is_max(0) {
        return 0;
    }
    let (mut lo, mut hi) = (0, n);
    while lo + 1 < hi {
        let m = (lo + hi) / 2;
        if is_max(m) {
            return m;
        }
        let ls = up(lo);
        let ms = up(m);
        if ls && !ms {
            hi = m;
        } else if !ls && ms {
            lo = m;
        } else if ls {
            if cmp(m, lo) == Ordering::Less {
                hi = m;
            } else {
                lo = m;
            }
        } else if cmp(m, lo) == Ordering::Greater {
            hi = m;
        } else {
            lo = m;
        }
    }
    lo
}

pub fn convex_hull<T: PointType>(mut poly: Vec<Point<T>>) -> Vec<Point<T>> {
    if poly.len() <= 1 {
        return poly;
    }

    poly.sort_by(partial_cmp);

    let mut h = vec![Point::default(); poly.len() + 1];
    let mut len = 0;
    let mut ed = 0;
    for _ in 0..2 {
        for p in &poly {
            while len >= ed + 2
                && matches!(
                    h[len - 2].orientation(&h[len - 1], p),
                    Orientation::Clockwise | Orientation::Collinear
                )
            {
                len -= 1;
            }
            h[len] = *p;
            len += 1;
        }
        len -= 1;
        ed = len;
        poly.reverse();
    }

    h[..len - (len == 2 && h[0] == h[1]) as usize].to_vec()
}

/// Point-in-strict-CCW-convex-hull test in `O(log n)`: returns `-1` (outside), `0` (boundary), or `1` (strictly inside).
/// Handles `h.len() <= 2`; uses `i128` predicates (safe for `|coords| <= 4e18`).
pub fn point_in_convex_hull(h: &[Point<i64>], p: Point<i64>) -> i8 {
    let n = h.len();
    if n == 0 {
        return -1;
    }
    if n == 1 {
        return if p == h[0] { 0 } else { -1 };
    }
    if n == 2 {
        return if on_segment(h[0], h[1], p) { 0 } else { -1 };
    }

    let o1 = cross_i128(h[0], h[1], p);
    let o2 = cross_i128(h[0], h[n - 1], p);
    if o1 < 0 || o2 > 0 {
        return -1;
    }
    if o1 == 0 {
        return if on_segment(h[0], h[1], p) { 0 } else { -1 };
    }
    if o2 == 0 {
        return if on_segment(h[0], h[n - 1], p) { 0 } else { -1 };
    }

    let (mut lo, mut hi) = (1, n - 1);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if cross_i128(h[0], h[mid], p) >= 0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let c = cross_i128(h[lo], h[lo + 1], p);
    if c < 0 {
        -1
    } else if c == 0 {
        0
    } else {
        1
    }
}

/// Squared diameter of a strict CCW convex hull `h` via rotating calipers in `O(n)`.
/// Returns `(max_dist2, i, j)`; assumes final squared distance fits in `i64` (`|coords| <= ~1.5e9`).
pub fn hull_diameter(h: &[Point<i64>]) -> (i64, usize, usize) {
    let n = h.len();
    if n <= 1 {
        return (0, 0, 0);
    }
    if n == 2 {
        return (dist2_i128(h[0], h[1]) as i64, 0, 1);
    }
    let mut best = (0i128, 0usize, 0usize);
    let mut consider = |i: usize, j: usize| {
        let d = dist2_i128(h[i], h[j]);
        if d > best.0 {
            best = (d, i, j);
        }
    };
    let mut j = 1usize;
    for i in 0..n {
        let ni = (i + 1) % n;
        while cross_i128(h[i], h[ni], h[(j + 1) % n]) > cross_i128(h[i], h[ni], h[j]) {
            j = (j + 1) % n;
        }
        consider(i, j);
        consider(i, (j + 1) % n);
    }
    (best.0 as i64, best.1, best.2)
}

/// Intersects infinite line `a..b` with strict CCW convex hull `h` in `O(log n)`.
/// Returns `None` if disjoint (or `a == b` with `h.len() > 1`), else `Some(((u1, v1), (u2, v2)))` where `(u, u)` is vertex `h[u]` and `(u, v)` with `u != v` is a strict crossing of edge `h[u]..h[v]`.
pub fn line_hull_intersection(
    h: &[Point<i64>],
    a: Point<i64>,
    b: Point<i64>,
) -> Option<((usize, usize), (usize, usize))> {
    let n = h.len();
    if n == 0 || a == b {
        return None;
    }
    if n == 1 {
        return if cross_i128(a, b, h[0]) == 0 {
            Some(((0, 0), (0, 0)))
        } else {
            None
        };
    }
    if n == 2 {
        let c0 = cross_i128(a, b, h[0]);
        let c1 = cross_i128(a, b, h[1]);
        if (c0 > 0 && c1 > 0) || (c0 < 0 && c1 < 0) {
            return None;
        }
        if c0 == 0 && c1 == 0 {
            return Some(((0, 0), (1, 1)));
        }
        if c0 == 0 {
            return Some(((0, 0), (0, 0)));
        }
        if c1 == 0 {
            return Some(((1, 1), (1, 1)));
        }
        return Some(((0, 1), (0, 1)));
    }

    let left_normal = Point::new(-(b.y - a.y), b.x - a.x);
    let hi_idx = cyclic_argmax(n, |i, j| {
        dot_i128(left_normal, h[i]).cmp(&dot_i128(left_normal, h[j]))
    });
    let lo_idx = cyclic_argmax(n, |i, j| {
        dot_i128(left_normal, h[j]).cmp(&dot_i128(left_normal, h[i]))
    });

    let side_hi = cross_i128(a, b, h[hi_idx]);
    let side_lo = cross_i128(a, b, h[lo_idx]);
    if side_hi < 0 || side_lo > 0 {
        return None;
    }

    let touch_at = |idx: usize| -> ((usize, usize), (usize, usize)) {
        let prev = (idx + n - 1) % n;
        let next = (idx + 1) % n;
        if cross_i128(a, b, h[prev]) == 0 {
            ((prev, prev), (idx, idx))
        } else if cross_i128(a, b, h[next]) == 0 {
            ((idx, idx), (next, next))
        } else {
            ((idx, idx), (idx, idx))
        }
    };
    if side_hi == 0 {
        return Some(touch_at(hi_idx));
    }
    if side_lo == 0 {
        return Some(touch_at(lo_idx));
    }

    let len1 = (hi_idx + n - lo_idx) % n;
    let (mut l, mut r) = (0, len1);
    while l < r {
        let m = (l + r) / 2;
        if cross_i128(a, b, h[(lo_idx + m) % n]) >= 0 {
            r = m;
        } else {
            l = m + 1;
        }
    }
    let v1 = (lo_idx + l) % n;
    let hit1 = if cross_i128(a, b, h[v1]) == 0 {
        (v1, v1)
    } else {
        ((v1 + n - 1) % n, v1)
    };

    let len2 = (lo_idx + n - hi_idx) % n;
    let (mut l, mut r) = (0, len2);
    while l < r {
        let m = (l + r) / 2;
        if cross_i128(a, b, h[(hi_idx + m) % n]) <= 0 {
            r = m;
        } else {
            l = m + 1;
        }
    }
    let v2 = (hi_idx + l) % n;
    let hit2 = if cross_i128(a, b, h[v2]) == 0 {
        (v2, v2)
    } else {
        ((v2 + n - 1) % n, v2)
    };

    Some((hit1, hit2))
}

/// Finds `(right_idx, left_idx)` tangent vertex indices on strict CCW convex hull `h` from `p` in `O(log n)`.
/// Returns `None` if `p` is inside/on `h` or `h` is empty; `right_idx` has `cross(p, h[r], h[i]) >= 0` for all `i`, and `left_idx` has `cross(p, h[l], h[i]) <= 0`.
pub fn convex_hull_tangents(h: &[Point<i64>], p: Point<i64>) -> Option<(usize, usize)> {
    if point_in_convex_hull(h, p) >= 0 {
        return None;
    }
    let n = h.len();
    if n == 1 {
        return Some((0, 0));
    }
    if n == 2 {
        let c = cross_i128(p, h[0], h[1]);
        return if c > 0 {
            Some((0, 1))
        } else if c < 0 {
            Some((1, 0))
        } else if dist2_i128(p, h[0]) <= dist2_i128(p, h[1]) {
            Some((0, 0))
        } else {
            Some((1, 1))
        };
    }

    let r = cyclic_argmax(n, |i, j| cross_i128(p, h[i], h[j]).cmp(&0));
    let l = cyclic_argmax(n, |i, j| cross_i128(p, h[j], h[i]).cmp(&0));
    Some((r, l))
}

/// Minkowski sum `A + B` of two strict CCW convex polygons in `O(|a| + |b|)`.
/// Rotates both polygons to start at their `(min y, min x)` vertex and merges edges by exact polar angle.
pub fn minkowski_sum(a: &[Point<i64>], b: &[Point<i64>]) -> Vec<Point<i64>> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    if a.len() == 1 {
        return b.iter().map(|&p| a[0] + p).collect();
    }
    if b.len() == 1 {
        return a.iter().map(|&p| p + b[0]).collect();
    }

    let rot = |poly: &[Point<i64>]| -> Vec<Point<i64>> {
        let start = (0..poly.len())
            .min_by_key(|&i| (poly[i].y, poly[i].x))
            .unwrap();
        let mut v = Vec::with_capacity(poly.len());
        v.extend_from_slice(&poly[start..]);
        v.extend_from_slice(&poly[..start]);
        v
    };
    let pa = rot(a);
    let pb = rot(b);
    let (na, nb) = (pa.len(), pb.len());
    let (mut i, mut j) = (0, 0);
    let mut res = Vec::with_capacity(na + nb);
    while i < na || j < nb {
        res.push(pa[i % na] + pb[j % nb]);
        let ord = if i == na {
            Ordering::Greater
        } else if j == nb {
            Ordering::Less
        } else {
            polar_cmp(
                Point::default(),
                pa[(i + 1) % na] - pa[i],
                pb[(j + 1) % nb] - pb[j],
            )
        };
        match ord {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn brute_tangents(h: &[Point<i64>], p: Point<i64>) -> (usize, usize) {
        let n = h.len();
        let mut r = 0;
        let mut l = 0;
        for i in 1..n {
            if cross_i128(p, h[r], h[i]) < 0 {
                r = i;
            }
            if cross_i128(p, h[l], h[i]) > 0 {
                l = i;
            }
        }
        (r, l)
    }

    #[test]
    fn test_convex_hull() {
        let points = vec![
            Point::new(0, 0),
            Point::new(3, 3),
            Point::new(0, 3),
            Point::new(3, 0),
            Point::new(1, 1),
            Point::new(2, 1),
            Point::new(1, 2),
            Point::new(2, 2),
        ];
        let hull = convex_hull(points);
        assert_eq!(hull.len(), 4);
        assert_eq!(hull[0], Point::new(0, 0));
        assert_eq!(hull[1], Point::new(3, 0));
        assert_eq!(hull[2], Point::new(3, 3));
        assert_eq!(hull[3], Point::new(0, 3));

        assert_eq!(point_in_convex_hull(&hull, Point::new(1, 1)), 1);
        assert_eq!(point_in_convex_hull(&hull, Point::new(0, 2)), 0);
        assert_eq!(point_in_convex_hull(&hull, Point::new(4, 2)), -1);

        let (d2, _, _) = hull_diameter(&hull);
        assert_eq!(d2, 18);

        assert_eq!(
            line_hull_intersection(&hull, Point::new(-1, 1), Point::new(4, 2)),
            Some(((1, 2), (3, 0)))
        );
        assert_eq!(
            line_hull_intersection(&hull, Point::new(-1, 0), Point::new(4, 0)),
            Some(((0, 0), (1, 1)))
        );
        assert_eq!(
            line_hull_intersection(&hull, Point::new(-1, 4), Point::new(4, 4)),
            None
        );
    }

    #[test]
    fn random_hull_operations() {
        let mut rng = StdRng::seed_from_u64(31415);
        for _ in 0..200 {
            let n = rng.gen_range(1..=35);
            let pts: Vec<_> = (0..n)
                .map(|_| Point::new(rng.gen_range(-50..=50), rng.gen_range(-50..=50)))
                .collect();
            let h = convex_hull(pts);
            let m = h.len();

            // Diameter vs brute force
            let mut brute_d2 = 0i128;
            for i in 0..m {
                for j in (i + 1)..m {
                    brute_d2 = brute_d2.max(dist2_i128(h[i], h[j]));
                }
            }
            let (got_d2, i, j) = hull_diameter(&h);
            assert_eq!(got_d2 as i128, brute_d2);
            if m >= 1 {
                assert_eq!(dist2_i128(h[i], h[j]), brute_d2);
            }

            // Point in hull & tangents vs brute force
            for _ in 0..10 {
                let p = Point::new(rng.gen_range(-70..=70), rng.gen_range(-70..=70));
                let loc = point_in_convex_hull(&h, p);
                if m >= 3 {
                    let mut all_pos = true;
                    let mut all_nonneg = true;
                    for k in 0..m {
                        let c = cross_i128(h[k], h[(k + 1) % m], p);
                        if c <= 0 {
                            all_pos = false;
                        }
                        if c < 0 {
                            all_nonneg = false;
                        }
                    }
                    let expected = if all_pos {
                        1
                    } else if all_nonneg {
                        0
                    } else {
                        -1
                    };
                    assert_eq!(loc, expected);
                }

                let tang = convex_hull_tangents(&h, p);
                if loc >= 0 {
                    assert_eq!(tang, None);
                } else if m >= 3 {
                    let (r, l) = tang.unwrap();
                    let (br, bl) = brute_tangents(&h, p);
                    for k in 0..m {
                        assert!(cross_i128(p, h[r], h[k]) >= 0);
                        assert!(cross_i128(p, h[l], h[k]) <= 0);
                    }
                    assert_eq!(cross_i128(p, h[r], h[br]), 0);
                    assert_eq!(cross_i128(p, h[l], h[bl]), 0);
                }
            }

            // line_hull_intersection vs brute force
            if m >= 3 {
                for _ in 0..10 {
                    let a = Point::new(rng.gen_range(-60..=60), rng.gen_range(-60..=60));
                    let mut b = Point::new(rng.gen_range(-60..=60), rng.gen_range(-60..=60));
                    if a == b {
                        b.x += 1;
                    }
                    let mut expected_hits: Vec<(usize, usize)> = Vec::new();
                    for k in 0..m {
                        if cross_i128(a, b, h[k]) == 0 {
                            expected_hits.push((k, k));
                        } else {
                            let nk = (k + 1) % m;
                            let s1 = cross_i128(a, b, h[k]).signum();
                            let s2 = cross_i128(a, b, h[nk]).signum();
                            if s1 * s2 < 0 {
                                expected_hits.push((k, nk));
                            }
                        }
                    }
                    expected_hits.sort();
                    let got = line_hull_intersection(&h, a, b);
                    if expected_hits.is_empty() {
                        assert_eq!(got, None);
                    } else {
                        let (h1, h2) = got.unwrap();
                        let mut got_hits = if h1 == h2 { vec![h1] } else { vec![h1, h2] };
                        got_hits.sort();
                        assert_eq!(got_hits, expected_hits);
                    }
                }
            }
        }

        // Minkowski sum vs brute-force convex hull of pairwise sums
        for _ in 0..50 {
            let gen_hull = |rng: &mut StdRng| {
                let k = rng.gen_range(1..=15);
                let pts: Vec<_> = (0..k)
                    .map(|_| Point::new(rng.gen_range(-30..=30), rng.gen_range(-30..=30)))
                    .collect();
                convex_hull(pts)
            };
            let ha = gen_hull(&mut rng);
            let hb = gen_hull(&mut rng);
            let ms = minkowski_sum(&ha, &hb);
            let mut pairs = Vec::new();
            for &pa in &ha {
                for &pb in &hb {
                    pairs.push(pa + pb);
                }
            }
            let expected = convex_hull(pairs);
            let got = convex_hull(ms);
            assert_eq!(got, expected);
        }
    }
}

