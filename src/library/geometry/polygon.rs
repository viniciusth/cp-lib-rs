use crate::library::geometry::line::on_segment;
use crate::library::geometry::point::Point;

const EPS: f64 = 1e-9;

/// Point location relative to a polygon.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum PointLoc {
    Inside,
    OnBoundary,
    Outside,
}

#[inline]
fn cross_i128(a: Point<i64>, b: Point<i64>, c: Point<i64>) -> i128 {
    (b.x as i128 - a.x as i128) * (c.y as i128 - a.y as i128)
        - (b.y as i128 - a.y as i128) * (c.x as i128 - a.x as i128)
}

/// Twice the signed area of a simple polygon (positive if CCW, negative if CW).
/// Uses `i128` accumulation; assumes final 2x area fits in `i64`.
pub fn polygon_area2(poly: &[Point<i64>]) -> i64 {
    let n = poly.len();
    if n < 3 {
        return 0;
    }
    let mut area2 = 0i128;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        area2 += a.x as i128 * b.y as i128 - a.y as i128 * b.x as i128;
    }
    area2 as i64
}

/// Centroid (center of mass) of a non-degenerate simple polygon in `O(n)`.
/// Translates by `poly[0]` internally for stability; falls back to vertex average if `|area| < EPS`.
pub fn polygon_centroid(poly: &[Point<f64>]) -> Point<f64> {
    let n = poly.len();
    if n == 0 {
        return Point::default();
    }
    let base = poly[0];
    let mut area2 = 0.0;
    let mut cx = 0.0;
    let mut cy = 0.0;
    for i in 0..n {
        let a = poly[i] - base;
        let b = poly[(i + 1) % n] - base;
        let c = a.cross(&b);
        area2 += c;
        cx += (a.x + b.x) * c;
        cy += (a.y + b.y) * c;
    }
    if area2.abs() < EPS {
        let mut sum = Point::default();
        for &p in poly {
            sum = sum + p;
        }
        return Point::new(sum.x / n as f64, sum.y / n as f64);
    }
    Point::new(base.x + cx / (3.0 * area2), base.y + cy / (3.0 * area2))
}

/// Exact point-in-simple-polygon test via ray-casting in `O(n)` (works for CCW or CW, convex or non-convex).
/// Uses `i128` cross products; safe for all `|coords| <= 4e18`.
pub fn point_in_polygon(poly: &[Point<i64>], p: Point<i64>) -> PointLoc {
    let n = poly.len();
    if n == 0 {
        return PointLoc::Outside;
    }
    let mut inside = false;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        if on_segment(a, b, p) {
            return PointLoc::OnBoundary;
        }
        if (a.y > p.y) != (b.y > p.y) {
            let c = cross_i128(a, b, p);
            if (b.y > a.y && c > 0) || (a.y > b.y && c < 0) {
                inside = !inside;
            }
        }
    }
    if inside {
        PointLoc::Inside
    } else {
        PointLoc::Outside
    }
}

/// Clips simple/convex polygon `poly` to the closed left half-plane of directed line `a -> b` (`O(n)`).
/// Deduplicates consecutive points within `EPS`; returns empty if fewer than 3 vertices remain.
pub fn polygon_cut(poly: &[Point<f64>], a: Point<f64>, b: Point<f64>) -> Vec<Point<f64>> {
    let n = poly.len();
    if n < 3 {
        return vec![];
    }
    let dir = b - a;
    let mut res: Vec<Point<f64>> = Vec::with_capacity(n + 1);
    let push_pt = |out: &mut Vec<Point<f64>>, p: Point<f64>| {
        if let Some(&last) = out.last() {
            if last.dist2(&p) < EPS * EPS {
                return;
            }
        }
        out.push(p);
    };

    for i in 0..n {
        let cur = poly[i];
        let prev = poly[(i + n - 1) % n];
        let sc = dir.cross(&(cur - a)) < 0.0;
        let sp = dir.cross(&(prev - a)) < 0.0;
        if sc != sp {
            let c = prev - cur;
            let den = dir.cross(&c);
            if den.abs() >= EPS {
                let t = dir.cross(&(a - cur)) / den;
                push_pt(&mut res, Point::new(cur.x + t * c.x, cur.y + t * c.y));
            }
        }
        if !sc {
            push_pt(&mut res, cur);
        }
    }
    if res.len() >= 2 && res[0].dist2(res.last().unwrap()) < EPS * EPS {
        res.pop();
    }
    if res.len() < 3 {
        vec![]
    } else {
        res
    }
}

/// Total area of the union of simple polygons in `O(E^2 log E)` where `E` is total vertices (KACTL algorithm).
/// Normalizes any CW polygon to CCW automatically; assumes each input polygon is simple (no self-intersections).
pub fn polygon_union(polys: &[Vec<Point<f64>>]) -> f64 {
    let mut ccw_polys: Vec<Vec<Point<f64>>> = Vec::with_capacity(polys.len());
    for poly in polys {
        if poly.len() < 3 {
            continue;
        }
        let mut area2 = 0.0;
        for i in 0..poly.len() {
            area2 += poly[i].cross(&poly[(i + 1) % poly.len()]);
        }
        if area2.abs() < EPS {
            continue;
        }
        let mut p = poly.clone();
        if area2 < 0.0 {
            p.reverse();
        }
        ccw_polys.push(p);
    }

    let side_of = |a: Point<f64>, b: Point<f64>, p: Point<f64>| -> i32 {
        let d = b - a;
        let len = d.dot(&d).sqrt();
        let s = d.cross(&(p - a)) / len;
        if s > EPS {
            1
        } else if s < -EPS {
            -1
        } else {
            0
        }
    };
    let rat = |a: Point<f64>, b: Point<f64>| -> f64 {
        if b.x.abs() > b.y.abs() {
            a.x / b.x
        } else {
            a.y / b.y
        }
    };

    let mut ret = 0.0;
    for i in 0..ccw_polys.len() {
        let n = ccw_polys[i].len();
        for k in 0..n {
            let a = ccw_polys[i][k];
            let b = ccw_polys[i][(k + 1) % n];
            if a.dist2(&b) < EPS * EPS {
                continue;
            }
            let mut segs: Vec<(f64, i32)> = vec![(0.0, 0), (1.0, 0)];
            for j in 0..ccw_polys.len() {
                if i == j {
                    continue;
                }
                let m = ccw_polys[j].len();
                for l in 0..m {
                    let c = ccw_polys[j][l];
                    let d = ccw_polys[j][(l + 1) % m];
                    let sc = side_of(a, b, c);
                    let sd = side_of(a, b, d);
                    if sc != sd {
                        let sa = c.signed_area(&d, &a);
                        let sb = c.signed_area(&d, &b);
                        if sc.min(sd) < 0 {
                            segs.push((sa / (sa - sb), (sc - sd).signum()));
                        }
                    } else if sc == 0 && sd == 0 && j < i && (b - a).dot(&(d - c)) > 0.0 {
                        segs.push((rat(c - a, b - a), 1));
                        segs.push((rat(d - a, b - a), -1));
                    }
                }
            }
            segs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap().then_with(|| x.1.cmp(&y.1)));
            for s in &mut segs {
                s.0 = s.0.clamp(0.0, 1.0);
            }
            let mut sum = 0.0;
            let mut cnt = 0;
            for idx in 0..segs.len() - 1 {
                cnt += segs[idx].1;
                if cnt == 0 {
                    sum += segs[idx + 1].0 - segs[idx].0;
                }
            }
            ret += a.cross(&b) * sum;
        }
    }
    ret * 0.5
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_area_centroid_and_pip() {
        let sq = vec![
            Point::new(0, 0),
            Point::new(4, 0),
            Point::new(4, 4),
            Point::new(0, 4),
        ];
        assert_eq!(polygon_area2(&sq), 32);
        let mut sq_cw = sq.clone();
        sq_cw.reverse();
        assert_eq!(polygon_area2(&sq_cw), -32);

        let sq_f: Vec<_> = sq.iter().map(|p| p.map(|v| v as f64)).collect();
        let c = polygon_centroid(&sq_f);
        assert!((c.x - 2.0).abs() < 1e-9 && (c.y - 2.0).abs() < 1e-9);

        // Non-convex L-shape
        let l_shape = vec![
            Point::new(0, 0),
            Point::new(4, 0),
            Point::new(4, 2),
            Point::new(2, 2),
            Point::new(2, 4),
            Point::new(0, 4),
        ];
        assert_eq!(
            point_in_polygon(&l_shape, Point::new(1, 1)),
            PointLoc::Inside
        );
        assert_eq!(
            point_in_polygon(&l_shape, Point::new(3, 3)),
            PointLoc::Outside
        );
        assert_eq!(
            point_in_polygon(&l_shape, Point::new(2, 2)),
            PointLoc::OnBoundary
        );
        assert_eq!(
            point_in_polygon(&l_shape, Point::new(1, 0)),
            PointLoc::OnBoundary
        );
        assert_eq!(
            point_in_polygon(&l_shape, Point::new(-1, 2)),
            PointLoc::Outside
        );
    }

    #[test]
    fn unit_cut_and_union() {
        let sq = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(4.0, 4.0),
            Point::new(0.0, 4.0),
        ];
        let cut = polygon_cut(&sq, Point::new(0.0, 2.0), Point::new(4.0, 2.0));
        assert_eq!(cut.len(), 4);
        for p in &cut {
            assert!(p.y >= 2.0 - 1e-9 && p.y <= 4.0 + 1e-9);
        }
        let mut area = 0.0;
        for i in 0..cut.len() {
            area += cut[i].cross(&cut[(i + 1) % cut.len()]);
        }
        assert!((area * 0.5 - 8.0).abs() < 1e-9);

        let r1 = vec![
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(2.0, 2.0),
            Point::new(0.0, 2.0),
        ];
        let r2 = vec![
            Point::new(1.0, 1.0),
            Point::new(3.0, 1.0),
            Point::new(3.0, 3.0),
            Point::new(1.0, 3.0),
        ];
        let r3 = vec![
            Point::new(0.0, 0.0),
            Point::new(0.0, 2.0),
            Point::new(2.0, 2.0),
            Point::new(2.0, 0.0),
        ]; // CW identical to r1
        assert!((polygon_union(&[r1.clone(), r2.clone()]) - 7.0).abs() < 1e-9);
        assert!((polygon_union(&[r1, r2, r3]) - 7.0).abs() < 1e-9);
    }

    #[test]
    fn random_union_axis_aligned_rectangles() {
        let mut rng = StdRng::seed_from_u64(777);
        for _ in 0..40 {
            let k = rng.gen_range(1..=6);
            let mut rects = Vec::new();
            let mut grid = [[false; 12]; 12];
            for _ in 0..k {
                let x1 = rng.gen_range(0..11);
                let x2 = rng.gen_range((x1 + 1)..=12);
                let y1 = rng.gen_range(0..11);
                let y2 = rng.gen_range((y1 + 1)..=12);
                for gx in x1..x2 {
                    for gy in y1..y2 {
                        grid[gx][gy] = true;
                    }
                }
                let mut r = vec![
                    Point::new(x1 as f64, y1 as f64),
                    Point::new(x2 as f64, y1 as f64),
                    Point::new(x2 as f64, y2 as f64),
                    Point::new(x1 as f64, y2 as f64),
                ];
                if rng.gen_bool(0.3) {
                    r.reverse();
                }
                rects.push(r);
            }
            let expected: usize = grid.iter().flatten().filter(|&&b| b).count();
            let got = polygon_union(&rects);
            assert!((got - expected as f64).abs() < 1e-7);
        }
    }
}
