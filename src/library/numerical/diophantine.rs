use crate::library::numerical::functions::ext_gcd;

/// All integer solutions of `a*x + b*y = c`, as `(x0 + t*dx, y0 + t*dy)` for every integer `t`.
///
/// Normalized so `dx >= 0` (x never decreases as `t` grows); if `dx == 0` (b == 0) then `dy > 0`.
/// `x0` is reduced to `[0, dx)` (or `y0` to `[0, dy)` when `dx == 0`) to keep values small.
/// Internals use i128, so intermediate products don't overflow for i64 inputs.
#[derive(Debug, Clone, Copy)]
pub struct Diophantine {
    pub g: i64,
    pub x0: i64,
    pub y0: i64,
    pub dx: i64,
    pub dy: i64,
}

impl Diophantine {
    /// `None` if there is no solution. Also `None` for `a == b == 0`
    /// (either no solution, or every pair is one when `c == 0`).
    pub fn new(a: i64, b: i64, c: i64) -> Option<Self> {
        if a == 0 && b == 0 {
            return None;
        }
        let (g, xg, yg) = ext_gcd(a, b);
        if c % g != 0 {
            return None;
        }
        let (mut dx, mut dy) = (b / g, -a / g);
        if dx < 0 || (dx == 0 && dy < 0) {
            dx = -dx;
            dy = -dy;
        }
        let k = (c / g) as i128;
        let (mut x0, mut y0) = (xg as i128 * k, yg as i128 * k);
        let t = if dx > 0 {
            floor_div(x0, dx as i128)
        } else {
            floor_div(y0, dy as i128)
        };
        x0 -= t * dx as i128;
        y0 -= t * dy as i128;
        Some(Self {
            g,
            x0: x0 as i64,
            y0: y0 as i64,
            dx,
            dy,
        })
    }

    /// The solution for parameter `t`.
    pub fn at(&self, t: i64) -> (i64, i64) {
        (self.x0 + t * self.dx, self.y0 + t * self.dy)
    }

    /// Inclusive range of `t` with `lo <= x(t) <= hi`, or `None` if empty.
    /// An unbounded side is returned as `i64::MIN` / `i64::MAX`.
    pub fn t_range_x(&self, lo: i64, hi: i64) -> Option<(i64, i64)> {
        t_range(self.x0, self.dx, Some(lo), Some(hi))
    }

    /// Inclusive range of `t` with `lo <= y(t) <= hi`, or `None` if empty.
    pub fn t_range_y(&self, lo: i64, hi: i64) -> Option<(i64, i64)> {
        t_range(self.y0, self.dy, Some(lo), Some(hi))
    }

    /// Inclusive range of `t` with the solution inside the box `[lx, rx] x [ly, ry]`.
    pub fn t_range_box(&self, lx: i64, rx: i64, ly: i64, ry: i64) -> Option<(i64, i64)> {
        let (l1, r1) = self.t_range_x(lx, rx)?;
        let (l2, r2) = self.t_range_y(ly, ry)?;
        let (l, r) = (l1.max(l2), r1.min(r2));
        (l <= r).then_some((l, r))
    }

    /// Number of solutions inside the box `[lx, rx] x [ly, ry]`.
    pub fn count_in_box(&self, lx: i64, rx: i64, ly: i64, ry: i64) -> i64 {
        self.t_range_box(lx, rx, ly, ry)
            .map_or(0, |(l, r)| r - l + 1)
    }

    /// Solution with the smallest `x >= lo`.
    pub fn min_x_at_least(&self, lo: i64) -> Option<(i64, i64)> {
        let t = pick(self.dx, t_range(self.x0, self.dx, Some(lo), None)?, true);
        Some(self.at(t))
    }

    /// Solution with the largest `x <= hi`.
    pub fn max_x_at_most(&self, hi: i64) -> Option<(i64, i64)> {
        let t = pick(self.dx, t_range(self.x0, self.dx, None, Some(hi))?, false);
        Some(self.at(t))
    }

    /// Solution with the smallest `y >= lo`.
    pub fn min_y_at_least(&self, lo: i64) -> Option<(i64, i64)> {
        let t = pick(self.dy, t_range(self.y0, self.dy, Some(lo), None)?, true);
        Some(self.at(t))
    }

    /// Solution with the largest `y <= hi`.
    pub fn max_y_at_most(&self, hi: i64) -> Option<(i64, i64)> {
        let t = pick(self.dy, t_range(self.y0, self.dy, None, Some(hi))?, false);
        Some(self.at(t))
    }
}

/// floor(a / b) for any signs, b != 0.
pub fn floor_div(a: i128, b: i128) -> i128 {
    let q = a / b;
    if a % b != 0 && ((a < 0) != (b < 0)) {
        q - 1
    } else {
        q
    }
}

/// ceil(a / b) for any signs, b != 0.
pub fn ceil_div(a: i128, b: i128) -> i128 {
    let q = a / b;
    if a % b != 0 && ((a < 0) == (b < 0)) {
        q + 1
    } else {
        q
    }
}

/// Inclusive range of `t` with `lo <= base + t*step <= hi` (`None` bound = unbounded),
/// clamped to i64.
fn t_range(base: i64, step: i64, lo: Option<i64>, hi: Option<i64>) -> Option<(i64, i64)> {
    if step == 0 {
        let ok = lo.map_or(true, |lo| lo <= base) && hi.map_or(true, |hi| base <= hi);
        return ok.then_some((i64::MIN, i64::MAX));
    }
    let (base, step) = (base as i128, step as i128);
    let (mut l, mut r) = (i64::MIN as i128, i64::MAX as i128);
    if let Some(lo) = lo {
        let v = lo as i128 - base;
        if step > 0 {
            l = l.max(ceil_div(v, step));
        } else {
            r = r.min(floor_div(v, step));
        }
    }
    if let Some(hi) = hi {
        let v = hi as i128 - base;
        if step > 0 {
            r = r.min(floor_div(v, step));
        } else {
            l = l.max(ceil_div(v, step));
        }
    }
    (l <= r).then_some((l as i64, r as i64))
}

/// From a t-range, the t giving the min (or max) value of `base + t*step`.
fn pick(step: i64, (l, r): (i64, i64), min: bool) -> i64 {
    match (step.signum(), min) {
        (0, _) => l.max(0).min(r),
        (1, true) | (-1, false) => l,
        _ => r,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small() {
        // 4x + 6y = 10: (1, 1), (4, -1), ...
        let d = Diophantine::new(4, 6, 10).unwrap();
        assert_eq!((d.g, d.dx, d.dy), (2, 3, -2));
        assert_eq!(d.min_x_at_least(2), Some((4, -1)));
        assert_eq!(d.max_y_at_most(0), Some((4, -1)));
        assert_eq!(d.count_in_box(0, 10, -10, 10), 4); // x = 1, 4, 7, 10
        assert!(Diophantine::new(4, 6, 7).is_none());
    }

    #[test]
    fn brute() {
        let r = -7i64..=7;
        for a in r.clone() {
            for b in r.clone() {
                for c in -12i64..=12 {
                    if a == 0 && b == 0 {
                        assert!(Diophantine::new(a, b, c).is_none());
                        continue;
                    }
                    // every solution with |x| <= 300 (and |y| <= 300 when y is free)
                    let mut sols = vec![];
                    for x in -300i64..=300 {
                        if b != 0 {
                            if (c - a * x) % b == 0 {
                                sols.push((x, (c - a * x) / b));
                            }
                        } else if a * x == c {
                            sols.extend((-300i64..=300).map(|y| (x, y)));
                        }
                    }
                    let Some(d) = Diophantine::new(a, b, c) else {
                        assert!(sols.is_empty(), "missed {a} {b} {c}");
                        continue;
                    };
                    for t in -5..=5 {
                        let (x, y) = d.at(t);
                        assert_eq!(a * x + b * y, c);
                    }
                    let (lx, rx, ly, ry) = (-5, 6, -4, 7);
                    let cnt = sols
                        .iter()
                        .filter(|&&(x, y)| lx <= x && x <= rx && ly <= y && y <= ry)
                        .count() as i64;
                    assert_eq!(d.count_in_box(lx, rx, ly, ry), cnt, "{a} {b} {c}");

                    for lo in -6..=6 {
                        // within the window, compare the extreme coordinate only
                        let best = |f: &dyn Fn(&(i64, i64)) -> Option<i64>, min: bool| {
                            let it = sols.iter().filter_map(f);
                            if min {
                                it.min()
                            } else {
                                it.max()
                            }
                        };
                        let check =
                            |got: Option<(i64, i64)>,
                             want: Option<i64>,
                             coord: fn((i64, i64)) -> i64| {
                                if let Some(p) = got {
                                    assert_eq!(a * p.0 + b * p.1, c);
                                }
                                assert_eq!(got.map(coord), want, "{a} {b} {c} lo={lo}");
                            };
                        check(
                            d.min_x_at_least(lo),
                            best(&|p| (p.0 >= lo).then_some(p.0), true),
                            |p| p.0,
                        );
                        check(
                            d.max_x_at_most(lo),
                            best(&|p| (p.0 <= lo).then_some(p.0), false),
                            |p| p.0,
                        );
                        check(
                            d.min_y_at_least(lo),
                            best(&|p| (p.1 >= lo).then_some(p.1), true),
                            |p| p.1,
                        );
                        check(
                            d.max_y_at_most(lo),
                            best(&|p| (p.1 <= lo).then_some(p.1), false),
                            |p| p.1,
                        );
                    }
                }
            }
        }
    }
}
