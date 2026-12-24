use std::collections::VecDeque;

use crate::library::geometry::point::Point;

const EPS: f64 = 1e-9;
const BOX_INF: f64 = 1e9;

/// Directed half-plane keeping the left side of ray `p -> p + pq`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct HalfPlane {
    pub p: Point<f64>,
    pub pq: Point<f64>,
}

impl HalfPlane {
    pub fn new(p: Point<f64>, pq: Point<f64>) -> Self {
        Self { p, pq }
    }

    fn normalized(self) -> Option<(Self, f64)> {
        let len = self.pq.dot(&self.pq).sqrt();
        if len < EPS {
            return None;
        }
        let pq = Point::new(self.pq.x / len, self.pq.y / len);
        let angle = pq.y.atan2(pq.x);
        Some((Self { p: self.p, pq }, angle))
    }

    #[inline]
    fn out(&self, r: Point<f64>) -> bool {
        self.pq.cross(&(r - self.p)) < -EPS
    }
}

fn inter(a: &HalfPlane, b: &HalfPlane) -> Option<Point<f64>> {
    let den = a.pq.cross(&b.pq);
    if den.abs() < EPS {
        return None;
    }
    let alpha = (b.p - a.p).cross(&b.pq) / den;
    Some(Point::new(a.p.x + a.pq.x * alpha, a.p.y + a.pq.y * alpha))
}

/// Intersection of half-planes (CCW convex polygon) in `O(n log n)` via angle sort + deque.
/// Adds a `[-1e9, 1e9]^2` bounding box so unbounded intersections are clipped cleanly; returns empty if infeasible or degenerate (`< 3` vertices).
pub fn half_plane_intersection(planes: Vec<HalfPlane>) -> Vec<Point<f64>> {
    let mut items: Vec<(HalfPlane, f64)> = Vec::with_capacity(planes.len() + 4);
    for hp in planes {
        if let Some(n) = hp.normalized() {
            items.push(n);
        }
    }
    let inf = BOX_INF;
    let bbox = [
        HalfPlane::new(Point::new(-inf, -inf), Point::new(1.0, 0.0)),
        HalfPlane::new(Point::new(inf, -inf), Point::new(0.0, 1.0)),
        HalfPlane::new(Point::new(inf, inf), Point::new(-1.0, 0.0)),
        HalfPlane::new(Point::new(-inf, inf), Point::new(0.0, -1.0)),
    ];
    for hp in bbox {
        items.push(hp.normalized().unwrap());
    }

    items.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());

    // Merge parallel half-planes pointing in the same direction (including wrap-around at +/- pi).
    let mut unique: Vec<HalfPlane> = Vec::with_capacity(items.len());
    for (hp, _) in items {
        if let Some(last) = unique.last_mut() {
            if last.pq.cross(&hp.pq).abs() < EPS && last.pq.dot(&hp.pq) > 0.0 {
                if last.pq.cross(&(hp.p - last.p)) > 0.0 {
                    *last = hp;
                }
                continue;
            }
        }
        unique.push(hp);
    }
    if unique.len() >= 2 {
        let first = unique[0];
        let last = *unique.last().unwrap();
        if first.pq.cross(&last.pq).abs() < EPS && first.pq.dot(&last.pq) > 0.0 {
            if first.pq.cross(&(last.p - first.p)) > 0.0 {
                unique[0] = last;
            }
            unique.pop();
        }
    }

    let mut dq: VecDeque<HalfPlane> = VecDeque::new();
    for h in unique {
        while dq.len() >= 2 {
            let Some(pt) = inter(&dq[dq.len() - 1], &dq[dq.len() - 2]) else {
                return vec![];
            };
            if h.out(pt) {
                dq.pop_back();
            } else {
                break;
            }
        }
        while dq.len() >= 2 {
            let Some(pt) = inter(&dq[0], &dq[1]) else {
                return vec![];
            };
            if h.out(pt) {
                dq.pop_front();
            } else {
                break;
            }
        }
        dq.push_back(h);
    }

    while dq.len() >= 3 {
        let Some(pt) = inter(&dq[dq.len() - 1], &dq[dq.len() - 2]) else {
            return vec![];
        };
        if dq[0].out(pt) {
            dq.pop_back();
        } else {
            break;
        }
    }
    while dq.len() >= 3 {
        let Some(pt) = inter(&dq[0], &dq[1]) else {
            return vec![];
        };
        if dq[dq.len() - 1].out(pt) {
            dq.pop_front();
        } else {
            break;
        }
    }

    if dq.len() < 3 {
        return vec![];
    }

    let mut res: Vec<Point<f64>> = Vec::with_capacity(dq.len());
    for i in 0..dq.len() {
        let Some(pt) = inter(&dq[i], &dq[(i + 1) % dq.len()]) else {
            return vec![];
        };
        if let Some(&last) = res.last() {
            if last.dist2(&pt) < EPS * EPS {
                continue;
            }
        }
        res.push(pt);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::geometry::polygon::polygon_cut;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn poly_area(poly: &[Point<f64>]) -> f64 {
        let mut a = 0.0;
        for i in 0..poly.len() {
            a += poly[i].cross(&poly[(i + 1) % poly.len()]);
        }
        a * 0.5
    }

    #[test]
    fn unit_half_plane() {
        // Unit square [0, 2] x [0, 2]
        let planes = vec![
            HalfPlane::new(Point::new(0.0, 0.0), Point::new(1.0, 0.0)),
            HalfPlane::new(Point::new(2.0, 0.0), Point::new(0.0, 1.0)),
            HalfPlane::new(Point::new(2.0, 2.0), Point::new(-1.0, 0.0)),
            HalfPlane::new(Point::new(0.0, 2.0), Point::new(0.0, -1.0)),
            // Redundant outer plane
            HalfPlane::new(Point::new(-5.0, -5.0), Point::new(1.0, 0.0)),
        ];
        let res = half_plane_intersection(planes);
        assert_eq!(res.len(), 4);
        assert!((poly_area(&res) - 4.0).abs() < 1e-7);

        // Infeasible opposite half-planes
        let empty = half_plane_intersection(vec![
            HalfPlane::new(Point::new(0.0, 1.0), Point::new(1.0, 0.0)),
            HalfPlane::new(Point::new(0.0, 0.0), Point::new(-1.0, 0.0)),
        ]);
        assert!(empty.is_empty());
    }

    #[test]
    fn random_half_planes_vs_polygon_cut() {
        let mut rng = StdRng::seed_from_u64(2026);
        let box_poly = vec![
            Point::new(-100.0, -100.0),
            Point::new(100.0, -100.0),
            Point::new(100.0, 100.0),
            Point::new(-100.0, 100.0),
        ];
        for _ in 0..80 {
            let k = rng.gen_range(1..=15);
            let mut planes = vec![
                HalfPlane::new(Point::new(-100.0, -100.0), Point::new(1.0, 0.0)),
                HalfPlane::new(Point::new(100.0, -100.0), Point::new(0.0, 1.0)),
                HalfPlane::new(Point::new(100.0, 100.0), Point::new(-1.0, 0.0)),
                HalfPlane::new(Point::new(-100.0, 100.0), Point::new(0.0, -1.0)),
            ];
            let mut cut_poly = box_poly.clone();
            for _ in 0..k {
                let p = Point::new(
                    rng.gen_range(-20..=20) as f64,
                    rng.gen_range(-20..=20) as f64,
                );
                let mut pq = Point::new(
                    rng.gen_range(-10..=10) as f64,
                    rng.gen_range(-10..=10) as f64,
                );
                if pq.dot(&pq) < 1.0 {
                    pq = Point::new(1.0, 0.0);
                }
                planes.push(HalfPlane::new(p, pq));
                cut_poly = polygon_cut(&cut_poly, p, p + pq);
            }
            let hpi = half_plane_intersection(planes);
            let a_expected = poly_area(&cut_poly);
            let a_got = poly_area(&hpi);
            assert!((a_expected - a_got).abs() < 1e-4);
        }
    }
}
