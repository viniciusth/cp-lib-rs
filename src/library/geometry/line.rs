use std::cmp::Ordering;

use crate::library::geometry::point::Point;
use crate::library::math::fraction::Fraction;

const EPS: f64 = 1e-9;

#[inline]
fn cross_i128(a: Point<i64>, b: Point<i64>, c: Point<i64>) -> i128 {
    (b.x as i128 - a.x as i128) * (c.y as i128 - a.y as i128)
        - (b.y as i128 - a.y as i128) * (c.x as i128 - a.x as i128)
}

#[inline]
fn vec_cross_i128(a: Point<i64>, b: Point<i64>) -> i128 {
    a.x as i128 * b.y as i128 - a.y as i128 * b.x as i128
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[inline]
fn make_frac(num: i128, den: i128) -> Fraction<i64> {
    let g = gcd_i128(num, den);
    Fraction::new((num / g) as i64, (den / g) as i64)
}

#[inline]
fn to_frac_pt(p: Point<i64>) -> Point<Fraction<i64>> {
    Point::new(Fraction::from(p.x), Fraction::from(p.y))
}

#[inline]
fn pt_key(p: Point<i64>) -> (i64, i64) {
    (p.x, p.y)
}

/// Checks if integer point `p` lies on closed segment `a..b` (inclusive of endpoints).
/// Exact via `i128` cross product; safe for all `|coords| <= 4e18`.
pub fn on_segment(a: Point<i64>, b: Point<i64>, p: Point<i64>) -> bool {
    cross_i128(a, b, p) == 0
        && p.x >= a.x.min(b.x)
        && p.x <= a.x.max(b.x)
        && p.y >= a.y.min(b.y)
        && p.y <= a.y.max(b.y)
}

/// Checks if closed segments `a..b` and `c..d` intersect (including endpoints and collinear overlap).
/// Exact via `i128` orientation predicates; safe for all `|coords| <= 4e18`.
pub fn segments_intersect(a: Point<i64>, b: Point<i64>, c: Point<i64>, d: Point<i64>) -> bool {
    let oa = cross_i128(c, d, a).signum();
    let ob = cross_i128(c, d, b).signum();
    let oc = cross_i128(a, b, c).signum();
    let od = cross_i128(a, b, d).signum();
    if oa * ob < 0 && oc * od < 0 {
        return true;
    }
    on_segment(a, b, c) || on_segment(a, b, d) || on_segment(c, d, a) || on_segment(c, d, b)
}

/// Exact intersection of closed segments `a..b` and `c..d` in `Fraction<i64>`.
/// Returns `None` if disjoint, `Some((p, None))` for a single point, or `Some((p1, Some(p2)))` with `p1 < p2` for a collinear overlap.
/// Reduced numerator/denominator scale as `O(C^3)`/`O(C^2)`, so `|coords| <= 10^6` avoids `i64` overflow in `Fraction<i64>`.
pub fn segment_intersection_exact(
    a: Point<i64>,
    b: Point<i64>,
    c: Point<i64>,
    d: Point<i64>,
) -> Option<(Point<Fraction<i64>>, Option<Point<Fraction<i64>>>)> {
    if a == b && c == d {
        return if a == c {
            Some((to_frac_pt(a), None))
        } else {
            None
        };
    }
    if a == b {
        return if on_segment(c, d, a) {
            Some((to_frac_pt(a), None))
        } else {
            None
        };
    }
    if c == d {
        return if on_segment(a, b, c) {
            Some((to_frac_pt(c), None))
        } else {
            None
        };
    }

    let oa = cross_i128(c, d, a);
    let ob = cross_i128(c, d, b);
    let oc = cross_i128(a, b, c);
    let od = cross_i128(a, b, d);

    if oa.signum() * ob.signum() < 0 && oc.signum() * od.signum() < 0 {
        let den = ob - oa;
        let x = make_frac(a.x as i128 * ob - b.x as i128 * oa, den);
        let y = make_frac(a.y as i128 * ob - b.y as i128 * oa, den);
        return Some((Point::new(x, y), None));
    }

    if oa == 0 && ob == 0 {
        let (p1, p2) = if pt_key(a) <= pt_key(b) {
            (a, b)
        } else {
            (b, a)
        };
        let (q1, q2) = if pt_key(c) <= pt_key(d) {
            (c, d)
        } else {
            (d, c)
        };
        let lo = if pt_key(p1) >= pt_key(q1) { p1 } else { q1 };
        let hi = if pt_key(p2) <= pt_key(q2) { p2 } else { q2 };
        return match pt_key(lo).cmp(&pt_key(hi)) {
            Ordering::Greater => None,
            Ordering::Equal => Some((to_frac_pt(lo), None)),
            Ordering::Less => Some((to_frac_pt(lo), Some(to_frac_pt(hi)))),
        };
    }

    for &(seg_a, seg_b, pt) in &[(c, d, a), (c, d, b), (a, b, c), (a, b, d)] {
        if on_segment(seg_a, seg_b, pt) {
            return Some((to_frac_pt(pt), None));
        }
    }
    None
}

/// Exact intersection of infinite lines `a..b` and `c..d`, returning `None` if parallel or degenerate.
/// Reduced numerator/denominator scale as `O(C^3)`/`O(C^2)`, so `|coords| <= 10^6` avoids `i64` overflow in `Fraction<i64>`.
pub fn line_intersection_exact(
    a: Point<i64>,
    b: Point<i64>,
    c: Point<i64>,
    d: Point<i64>,
) -> Option<Point<Fraction<i64>>> {
    let ab = b - a;
    let cd = d - c;
    let den = vec_cross_i128(ab, cd);
    if den == 0 {
        return None;
    }
    let t_num = vec_cross_i128(c - a, cd);
    let x = make_frac(a.x as i128 * den + t_num * ab.x as i128, den);
    let y = make_frac(a.y as i128 * den + t_num * ab.y as i128, den);
    Some(Point::new(x, y))
}

/// Intersection of infinite lines `a..b` and `c..d` in `f64`; returns `None` if `|cross| < EPS` (`1e-9`).
pub fn line_intersection_f64(
    a: Point<f64>,
    b: Point<f64>,
    c: Point<f64>,
    d: Point<f64>,
) -> Option<Point<f64>> {
    let ab = b - a;
    let cd = d - c;
    let den = ab.cross(&cd);
    if den.abs() < EPS {
        return None;
    }
    let t = (c - a).cross(&cd) / den;
    Some(Point::new(a.x + t * ab.x, a.y + t * ab.y))
}

/// Euclidean distance from `p` to infinite line `a..b` (falls back to `|p - a|` if `|b - a| < EPS`).
pub fn point_line_dist(a: Point<f64>, b: Point<f64>, p: Point<f64>) -> f64 {
    let ab = b - a;
    let l2 = ab.dot(&ab);
    if l2 < EPS * EPS {
        return (p - a).dot(&(p - a)).sqrt();
    }
    ab.cross(&(p - a)).abs() / l2.sqrt()
}

/// Euclidean distance from `p` to closed segment `a..b`.
pub fn point_segment_dist(a: Point<f64>, b: Point<f64>, p: Point<f64>) -> f64 {
    let ab = b - a;
    let l2 = ab.dot(&ab);
    if l2 < EPS * EPS {
        return (p - a).dot(&(p - a)).sqrt();
    }
    let t = ((p - a).dot(&ab) / l2).clamp(0.0, 1.0);
    let proj = Point::new(a.x + t * ab.x, a.y + t * ab.y);
    (p - proj).dot(&(p - proj)).sqrt()
}

/// Orthogonal projection of `p` onto infinite line `a..b` (returns `a` if `|b - a| < EPS`).
pub fn line_projection(a: Point<f64>, b: Point<f64>, p: Point<f64>) -> Point<f64> {
    let ab = b - a;
    let l2 = ab.dot(&ab);
    if l2 < EPS * EPS {
        return a;
    }
    let t = (p - a).dot(&ab) / l2;
    Point::new(a.x + t * ab.x, a.y + t * ab.y)
}

/// Reflection of `p` across infinite line `a..b`.
pub fn line_reflection(a: Point<f64>, b: Point<f64>, p: Point<f64>) -> Point<f64> {
    let proj = line_projection(a, b, p);
    Point::new(2.0 * proj.x - p.x, 2.0 * proj.y - p.y)
}

/// Exact CCW polar angle comparator around `origin` starting from `+x` axis (`[0, 2pi)`).
/// Points equal to `origin` sort first; collinear rays in the same direction compare `Ordering::Equal`.
pub fn polar_cmp(origin: Point<i64>, a: Point<i64>, b: Point<i64>) -> Ordering {
    let da = a - origin;
    let db = b - origin;
    let half = |p: Point<i64>| -> u8 {
        if p.x == 0 && p.y == 0 {
            0
        } else if p.y > 0 || (p.y == 0 && p.x > 0) {
            1
        } else {
            2
        }
    };
    half(da)
        .cmp(&half(db))
        .then_with(|| 0i128.cmp(&vec_cross_i128(da, db)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn unit_segment_and_line_exact() {
        let a = Point::new(0, 0);
        let b = Point::new(4, 4);
        assert!(on_segment(a, b, Point::new(2, 2)));
        assert!(on_segment(a, b, a));
        assert!(!on_segment(a, b, Point::new(5, 5)));
        assert!(!on_segment(a, b, Point::new(2, 3)));
        assert!(on_segment(a, a, a));
        assert!(!on_segment(a, a, Point::new(1, 0)));

        let c = Point::new(0, 4);
        let d = Point::new(4, 0);
        assert!(segments_intersect(a, b, c, d));
        assert_eq!(
            segment_intersection_exact(a, b, c, d),
            Some((Point::new(Fraction::from(2), Fraction::from(2)), None))
        );

        let e = Point::new(2, 2);
        let f = Point::new(6, 6);
        assert_eq!(
            segment_intersection_exact(a, b, e, f),
            Some((
                Point::new(Fraction::from(2), Fraction::from(2)),
                Some(Point::new(Fraction::from(4), Fraction::from(4)))
            ))
        );

        let g = Point::new(4, 4);
        let h = Point::new(6, 6);
        assert_eq!(
            segment_intersection_exact(a, b, g, h),
            Some((Point::new(Fraction::from(4), Fraction::from(4)), None))
        );

        assert_eq!(
            line_intersection_exact(
                Point::new(0, 0),
                Point::new(3, 1),
                Point::new(0, 1),
                Point::new(3, 0)
            ),
            Some(Point::new(Fraction::new(3, 2), Fraction::new(1, 2)))
        );
        assert_eq!(
            line_intersection_exact(
                Point::new(0, 0),
                Point::new(2, 2),
                Point::new(1, 0),
                Point::new(3, 2)
            ),
            None
        );
    }

    #[test]
    fn unit_f64_distances_and_polar() {
        let a = Point::new(0.0, 0.0);
        let b = Point::new(4.0, 0.0);
        let p = Point::new(2.0, 3.0);
        assert!((point_line_dist(a, b, p) - 3.0).abs() < 1e-9);
        assert!((point_segment_dist(a, b, p) - 3.0).abs() < 1e-9);
        assert!((point_segment_dist(a, b, Point::new(7.0, 4.0)) - 5.0).abs() < 1e-9);
        let proj = line_projection(a, b, p);
        assert!((proj.x - 2.0).abs() < 1e-9 && proj.y.abs() < 1e-9);
        let refl = line_reflection(a, b, p);
        assert!((refl.x - 2.0).abs() < 1e-9 && (refl.y + 3.0).abs() < 1e-9);

        let origin = Point::new(1, 1);
        let mut pts = vec![
            Point::new(1, 0), // -y (270)
            Point::new(0, 1), // -x (180)
            Point::new(2, 1), // +x (0)
            Point::new(1, 2), // +y (90)
            Point::new(1, 1), // origin
        ];
        pts.sort_by(|&u, &v| polar_cmp(origin, u, v));
        assert_eq!(
            pts,
            vec![
                Point::new(1, 1),
                Point::new(2, 1),
                Point::new(1, 2),
                Point::new(0, 1),
                Point::new(1, 0),
            ]
        );
    }

    #[test]
    fn random_intersections_and_polar() {
        let mut rng = StdRng::seed_from_u64(42);
        for _ in 0..500 {
            let mut rp = || Point::new(rng.gen_range(-100..=100), rng.gen_range(-100..=100));
            let (a, b, c, d) = (rp(), rp(), rp(), rp());
            let inter = segment_intersection_exact(a, b, c, d);
            assert_eq!(inter.is_some(), segments_intersect(a, b, c, d));

            if let Some((p1, p2)) = inter {
                let pf = |p: Point<i64>| p.map(|v| Fraction::from(v));
                assert_eq!((pf(b) - pf(a)).cross(&(p1 - pf(a))), Fraction::from(0));
                assert_eq!((pf(d) - pf(c)).cross(&(p1 - pf(c))), Fraction::from(0));
                if let Some(q) = p2 {
                    assert!(p1 < q);
                    assert_eq!((pf(b) - pf(a)).cross(&(q - pf(a))), Fraction::from(0));
                }
            }

            if let Some(p_ex) = line_intersection_exact(a, b, c, d) {
                let p_fl = line_intersection_f64(
                    a.map(|v| v as f64),
                    b.map(|v| v as f64),
                    c.map(|v| v as f64),
                    d.map(|v| v as f64),
                )
                .unwrap();
                assert!((p_fl.x - p_ex.x.to_f64()).abs() < 1e-6);
                assert!((p_fl.y - p_ex.y.to_f64()).abs() < 1e-6);
            }
        }

        // Verify polar_cmp matches atan2 ordering on random nonzero vectors
        let origin = Point::new(5, -3);
        let mut pts: Vec<Point<i64>> = (0..100)
            .map(|_| {
                let mut p = Point::new(rng.gen_range(-20..=20), rng.gen_range(-20..=20));
                if p == origin {
                    p.x += 1;
                }
                p
            })
            .collect();
        pts.sort_by(|&u, &v| polar_cmp(origin, u, v));
        for w in pts.windows(2) {
            let ang = |p: Point<i64>| {
                let a = ((p.y - origin.y) as f64).atan2((p.x - origin.x) as f64);
                if a < 0.0 {
                    a + 2.0 * std::f64::consts::PI
                } else {
                    a
                }
            };
            assert!(ang(w[0]) <= ang(w[1]) + 1e-12);
        }
    }
}
