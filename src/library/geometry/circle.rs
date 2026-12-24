use std::f64::consts::PI;

use crate::library::geometry::line::line_projection;
use crate::library::geometry::point::Point;
use crate::library::numerical::xorshiftrplus::XRng;

const EPS: f64 = 1e-9;

/// Circle with center `c` and radius `r`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Circle {
    pub c: Point<f64>,
    pub r: f64,
}

impl Circle {
    pub fn new(c: Point<f64>, r: f64) -> Self {
        Self { c, r }
    }
}

/// Intersection points of circle `c` and infinite line `a..b` (0, 1, or 2 points within `EPS`).
pub fn circle_line_intersection(c: Circle, a: Point<f64>, b: Point<f64>) -> Vec<Point<f64>> {
    let ab = b - a;
    let l2 = ab.dot(&ab);
    if l2 < EPS * EPS || c.r < -EPS {
        return vec![];
    }
    let p = line_projection(a, b, c.c);
    let d2 = c.c.dist2(&p);
    let d = d2.sqrt();
    if d > c.r + EPS {
        return vec![];
    }
    if (d - c.r).abs() <= EPS {
        return vec![p];
    }
    let h = (c.r * c.r - d2).max(0.0).sqrt();
    let len = l2.sqrt();
    let u = Point::new(ab.x / len, ab.y / len);
    vec![
        Point::new(p.x - u.x * h, p.y - u.y * h),
        Point::new(p.x + u.x * h, p.y + u.y * h),
    ]
}

/// Intersection points of two non-concentric circles (0, 1, or 2 points within `EPS`).
/// Returns empty if concentric (`|c1 - c2| < EPS`).
pub fn circle_circle_intersection(c1: Circle, c2: Circle) -> Vec<Point<f64>> {
    let d2 = c1.c.dist2(&c2.c);
    let d = d2.sqrt();
    if d < EPS {
        return vec![];
    }
    if d > c1.r + c2.r + EPS || d + EPS < (c1.r - c2.r).abs() {
        return vec![];
    }
    let a = (c1.r * c1.r - c2.r * c2.r + d2) / (2.0 * d);
    let h2 = c1.r * c1.r - a * a;
    let u = Point::new((c2.c.x - c1.c.x) / d, (c2.c.y - c1.c.y) / d);
    let mid = Point::new(c1.c.x + u.x * a, c1.c.y + u.y * a);
    if (d - (c1.r + c2.r)).abs() <= EPS || (d - (c1.r - c2.r).abs()).abs() <= EPS || h2 <= 0.0 {
        return vec![mid];
    }
    let h = h2.sqrt();
    let perp = Point::new(-u.y, u.x);
    vec![
        Point::new(mid.x + perp.x * h, mid.y + perp.y * h),
        Point::new(mid.x - perp.x * h, mid.y - perp.y * h),
    ]
}

/// Area of intersection of two circles `c1` and `c2`.
pub fn circle_circle_area(c1: Circle, c2: Circle) -> f64 {
    if c1.r <= 0.0 || c2.r <= 0.0 {
        return 0.0;
    }
    let d = c1.c.dist2(&c2.c).sqrt();
    if d >= c1.r + c2.r {
        return 0.0;
    }
    if d <= (c1.r - c2.r).abs() {
        let r = c1.r.min(c2.r);
        return PI * r * r;
    }
    let (r1, r2) = (c1.r, c2.r);
    let a1 = ((r1 * r1 + d * d - r2 * r2) / (2.0 * r1 * d))
        .clamp(-1.0, 1.0)
        .acos();
    let a2 = ((r2 * r2 + d * d - r1 * r1) / (2.0 * r2 * d))
        .clamp(-1.0, 1.0)
        .acos();
    let kite = 0.5
        * ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
            .max(0.0)
            .sqrt();
    r1 * r1 * a1 + r2 * r2 * a2 - kite
}

/// Computes outer and inner tangent segments `(p1, p2)` with `p1` on `c1` and `p2` on `c2`.
/// Setting `c2.r = 0.0` yields point-to-circle tangents from `c2.c` to `c1`; returns empty for identical/concentric circles with no isolated tangency.
pub fn circle_tangents(c1: Circle, c2: Circle) -> Vec<(Point<f64>, Point<f64>)> {
    let mut out = Vec::new();
    let d = c2.c - c1.c;
    let d2 = d.dot(&d);
    let dist = d2.sqrt();
    if dist < EPS {
        return out;
    }
    let perp = Point::new(-d.y, d.x);

    let mut radii = vec![c2.r];
    if c2.r.abs() > EPS {
        radii.push(-c2.r);
    }
    for r2 in radii {
        let dr = c1.r - r2;
        if dist + EPS < dr.abs() {
            continue;
        }
        let h2 = d2 - dr * dr;
        if (dist - dr.abs()).abs() <= EPS || h2 <= 0.0 {
            let v = Point::new(d.x * dr / d2, d.y * dr / d2);
            out.push((
                Point::new(c1.c.x + v.x * c1.r, c1.c.y + v.y * c1.r),
                Point::new(c2.c.x + v.x * r2, c2.c.y + v.y * r2),
            ));
        } else {
            let h = h2.sqrt();
            for sign in [-1.0, 1.0] {
                let v = Point::new(
                    (d.x * dr + perp.x * h * sign) / d2,
                    (d.y * dr + perp.y * h * sign) / d2,
                );
                out.push((
                    Point::new(c1.c.x + v.x * c1.r, c1.c.y + v.y * c1.r),
                    Point::new(c2.c.x + v.x * r2, c2.c.y + v.y * r2),
                ));
            }
        }
    }
    out
}

/// Circumcircle of three non-collinear points; returns `None` if collinear within `EPS`.
pub fn circumcircle(a: Point<f64>, b: Point<f64>, c: Point<f64>) -> Option<Circle> {
    let ab = b - a;
    let ac = c - a;
    let bc = c - b;
    let max_len = ab.dot(&ab).max(ac.dot(&ac)).max(bc.dot(&bc)).sqrt();
    let d = 2.0 * ab.cross(&ac);
    if max_len < EPS || d.abs() <= 2.0 * EPS * max_len {
        return None;
    }
    let ab2 = ab.dot(&ab);
    let ac2 = ac.dot(&ac);
    let center = Point::new(
        a.x + (ac.y * ab2 - ab.y * ac2) / d,
        a.y + (ab.x * ac2 - ac.x * ab2) / d,
    );
    let r = center.dist2(&a).sqrt();
    Some(Circle::new(center, r))
}

/// Area of intersection between circle `c` and simple polygon `poly` in `O(|poly|)` (works for CCW or CW).
pub fn circle_polygon_intersection(c: Circle, poly: &[Point<f64>]) -> f64 {
    let n = poly.len();
    if n < 3 || c.r <= 0.0 {
        return 0.0;
    }
    let arg = |p: Point<f64>, q: Point<f64>| p.cross(&q).atan2(p.dot(&q));
    let tri = |p: Point<f64>, q: Point<f64>| -> f64 {
        let r2 = 0.5 * c.r * c.r;
        let d = q - p;
        let dd = d.dot(&d);
        if dd < EPS * EPS {
            return 0.0;
        }
        let a = d.dot(&p) / dd;
        let b = (p.dot(&p) - c.r * c.r) / dd;
        let det = a * a - b;
        if det <= 0.0 {
            return arg(p, q) * r2;
        }
        let s = det.sqrt();
        let u1 = -a - s;
        let u2 = -a + s;
        if u2 <= 0.0 || u1 >= 1.0 {
            return arg(p, q) * r2;
        }
        let t1 = u1.max(0.0);
        let t2 = u2.min(1.0);
        let m1 = Point::new(p.x + d.x * t1, p.y + d.y * t1);
        let m2 = Point::new(p.x + d.x * t2, p.y + d.y * t2);
        arg(p, m1) * r2 + 0.5 * m1.cross(&m2) + arg(m2, q) * r2
    };

    let mut sum = 0.0;
    for i in 0..n {
        sum += tri(poly[i] - c.c, poly[(i + 1) % n] - c.c);
    }
    sum.abs()
}

/// Minimum enclosing circle via randomized iterative Welzl's algorithm in expected `O(n)` using `XRng`.
pub fn minimum_enclosing_circle(pts: &[Point<f64>]) -> Circle {
    if pts.is_empty() {
        return Circle::new(Point::default(), 0.0);
    }
    if pts.len() == 1 {
        return Circle::new(pts[0], 0.0);
    }
    let mut ps = pts.to_vec();
    let mut rng = XRng::new();
    rng.shuffle(&mut ps);

    let diam_circle = |a: Point<f64>, b: Point<f64>| -> Circle {
        let o = Point::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5);
        Circle::new(o, o.dist2(&a).sqrt())
    };
    let mut cur = Circle::new(ps[0], 0.0);
    let tol = 1.0 + 1e-8;

    for i in 0..ps.len() {
        if cur.c.dist2(&ps[i]).sqrt() > cur.r * tol {
            cur = Circle::new(ps[i], 0.0);
            for j in 0..i {
                if cur.c.dist2(&ps[j]).sqrt() > cur.r * tol {
                    cur = diam_circle(ps[i], ps[j]);
                    for k in 0..j {
                        if cur.c.dist2(&ps[k]).sqrt() > cur.r * tol {
                            cur = if let Some(cc) = circumcircle(ps[i], ps[j], ps[k]) {
                                cc
                            } else {
                                [
                                    diam_circle(ps[i], ps[j]),
                                    diam_circle(ps[i], ps[k]),
                                    diam_circle(ps[j], ps[k]),
                                ]
                                .into_iter()
                                .max_by(|u, v| u.r.partial_cmp(&v.r).unwrap())
                                .unwrap()
                            };
                        }
                    }
                }
            }
        }
    }
    cur
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_circles() {
        let c1 = Circle::new(Point::new(0.0, 0.0), 5.0);
        let pts = circle_line_intersection(c1, Point::new(-10.0, 3.0), Point::new(10.0, 3.0));
        assert_eq!(pts.len(), 2);
        for p in &pts {
            assert!((p.dist2(&c1.c).sqrt() - 5.0).abs() < 1e-7);
            assert!((p.y - 3.0).abs() < 1e-7);
        }

        let tan = circle_line_intersection(c1, Point::new(-1.0, 5.0), Point::new(1.0, 5.0));
        assert_eq!(tan.len(), 1);
        assert!((tan[0].x).abs() < 1e-7 && (tan[0].y - 5.0).abs() < 1e-7);

        let c2 = Circle::new(Point::new(6.0, 0.0), 5.0);
        let cc = circle_circle_intersection(c1, c2);
        assert_eq!(cc.len(), 2);
        for p in &cc {
            assert!((p.dist2(&c1.c).sqrt() - 5.0).abs() < 1e-7);
            assert!((p.dist2(&c2.c).sqrt() - 5.0).abs() < 1e-7);
        }

        // Identical radius full overlap
        assert!(
            (circle_circle_area(c1, Circle::new(Point::new(1.0, 0.0), 2.0)) - PI * 4.0).abs()
                < 1e-7
        );
        // Point-to-circle tangents
        let pt_tans = circle_tangents(
            Circle::new(Point::default(), 1.0),
            Circle::new(Point::new(2.0, 0.0), 0.0),
        );
        assert_eq!(pt_tans.len(), 2);
        for (p1, p2) in pt_tans {
            assert!((p1.dist2(&Point::default()).sqrt() - 1.0).abs() < 1e-7);
            assert!((p1.dot(&(p2 - p1))).abs() < 1e-7);
        }
        // Two equal circles separated -> 4 tangents
        assert_eq!(
            circle_tangents(
                Circle::new(Point::new(0.0, 0.0), 1.0),
                Circle::new(Point::new(4.0, 0.0), 1.0)
            )
            .len(),
            4
        );
        // Externally tangent -> 3 tangents
        assert_eq!(
            circle_tangents(
                Circle::new(Point::new(0.0, 0.0), 1.0),
                Circle::new(Point::new(2.0, 0.0), 1.0)
            )
            .len(),
            3
        );

        // Quarter circle area in [0, 2] x [0, 2]
        let sq = vec![
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(2.0, 2.0),
            Point::new(0.0, 2.0),
        ];
        let area = circle_polygon_intersection(Circle::new(Point::new(0.0, 0.0), 1.0), &sq);
        assert!((area - PI * 0.25).abs() < 1e-7);
    }

    #[test]
    fn random_mec_and_tangents() {
        let mut rng = StdRng::seed_from_u64(999);
        for _ in 0..80 {
            let n = rng.gen_range(1..=60);
            let pts: Vec<_> = (0..n)
                .map(|_| {
                    Point::new(
                        rng.gen_range(-100..=100) as f64,
                        rng.gen_range(-100..=100) as f64,
                    )
                })
                .collect();
            let mec = minimum_enclosing_circle(&pts);
            for &p in &pts {
                assert!(mec.c.dist2(&p).sqrt() <= mec.r + 1e-6);
            }
            if pts.len() >= 2 {
                // Verify minimality: at least 2 points on boundary (or 1 if all identical)
                let on_bnd = pts
                    .iter()
                    .filter(|&&p| (mec.c.dist2(&p).sqrt() - mec.r).abs() < 1e-5)
                    .count();
                if mec.r > 1e-7 {
                    assert!(on_bnd >= 2);
                }
            }
        }
    }
}
