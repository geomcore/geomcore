//! Near copies can meet at different parameters. Write the second parameter
//! in the first curve's coordinates, v = u + h. In a narrow band about the
//! diagonal the residual is D(u) + h V, where D = B - A and V is an average
//! of B' between u and v. Bound D directly, before cutting either curve.
//! Outside the band the ordinary pair search still has to settle every pair.

use super::{SameCarrier, dot, euclidean, norm, restrict, sub};
use crate::operations::intersect::CurveCurveOverlap;

type Coordinates = [f64; 3];
type Range = (f64, f64);

fn scaled(x: Coordinates, s: f64) -> Coordinates {
    x.map(|a| a * s)
}

fn derivative(points: &[Coordinates], width: f64) -> Vec<Coordinates> {
    points
        .windows(2)
        .map(|w| scaled(sub(w[1], w[0]), (points.len() - 1) as f64 / width))
        .collect()
}

#[derive(Clone, Copy)]
struct Ball {
    center: Coordinates,
    radius: f64,
}
impl Ball {
    fn over(points: &[Coordinates], pad: f64) -> Self {
        let center =
            std::array::from_fn(|i| points.iter().map(|p| p[i]).sum::<f64>() / points.len() as f64);
        let radius = points
            .iter()
            .map(|&p| norm(sub(p, center)))
            .fold(0.0, f64::max)
            + pad;
        Self { center, radius }
    }
    fn upper(self) -> f64 {
        norm(self.center) + self.radius
    }
    fn lower(self) -> f64 {
        norm(self.center) - self.radius
    }
    fn plus(self, h: f64, v: Self) -> Self {
        Self {
            center: sub(self.center, scaled(v.center, -h)),
            radius: self.radius + h.abs() * v.radius,
        }
    }
    fn dot_error(self, b: Self) -> f64 {
        self.radius * b.upper() + norm(self.center) * b.radius
    }
}

struct Span {
    range: Range,
    delta: Vec<Coordinates>,
    velocity: Vec<Coordinates>,
    acceleration: Vec<Coordinates>,
    pad: f64,
}

impl Span {
    fn bound(&self, p: &[Coordinates], (lo, hi): Range, pad: f64) -> Ball {
        let (a, b) = self.range;
        let mut cut = p.to_vec();
        let local = |u: f64| ((u - a) / (b - a)).clamp(0.0, 1.);
        if local(lo) >= 1.0 {
            return Ball {
                center: *p.last().unwrap(),
                radius: pad,
            };
        }
        restrict(&mut cut, local(lo), local(hi));
        Ball::over(&cut, pad)
    }
}

enum Slice {
    Apart,
    Within(Range),
    NoMinimum,
    Split,
}

struct Search {
    separated: bool,
    spans: Vec<Span>,
    first: Range,
    second: Range,
    tol: f64,
    band: f64,
    rounding: f64,
    left: usize,
    runs: Vec<(Range, Range)>,
}

impl SameCarrier<'_> {
    // A wider band needs stronger speed bounds. A narrower band
    // leaves more work to the hull search. Neither can hide contacts
    // because the search must prove separation at the band edges.
    pub(super) fn band(&self) -> f64 {
        let k = self.first.knots();
        (k[k.len() - 1] - k[0]) * 1e-4
    }

    pub(super) fn shifted_runs(&self, first: Range) -> Option<Vec<CurveCurveOverlap>> {
        // Require a continuous tangent across knots for the minimum test.
        let n = self.first.degree();
        let count = self.first.knots().len() - 1;
        if !(2..=12).contains(&n)
            || count > 128
            || [self.first, self.second].iter().any(|c| {
                c.multiplicities()[1..count]
                    .iter()
                    .any(|&m| m as usize >= n)
            })
        {
            return None;
        }
        let a = self.first.span_bezier_pieces();
        let b = self.second.span_bezier_pieces();
        let mut spans = Vec::new();
        // Allow for subtraction, restriction and the shift back to the
        // original parameter. Avoid ill-conditioned knot coordinates.
        let rounding = 8.0 * self.rounding;
        if rounding >= self.confusion {
            return None;
        }
        for c in [self.first, self.second] {
            for k in c.knots().windows(2) {
                let resolution = f64::EPSILON * k[0].abs().max(k[1].abs());
                if resolution > (k[1] - k[0]) * 1e-10 {
                    return None;
                }
            }
        }
        for (i, k) in self.first.knots().windows(2).enumerate() {
            let width = k[1] - k[0];
            let mut q: Vec<_> = b
                .piece(if self.reversed { count - 1 - i } else { i })
                .iter()
                .map(euclidean)
                .collect();
            if self.reversed {
                q.reverse();
            }
            let delta = q
                .iter()
                .zip(a.piece(i))
                .map(|(&y, x)| sub(y, euclidean(x)))
                .collect();
            let velocity = derivative(&q, width);
            let acceleration = derivative(&velocity, width);
            spans.push(Span {
                range: (k[0], k[1]),
                delta,
                velocity,
                acceleration,
                pad: 2.0 * rounding * n as f64 / width,
            });
        }
        let mut search = Search {
            separated: true,
            spans,
            first,
            second: self.on_first(self.second_range),
            tol: self.confusion,
            band: self.band(),
            rounding,
            left: 8192,
            runs: vec![],
        };
        for i in 0..count {
            let (a, b) = search.spans[i].range;
            let lo = a.max(first.0).max(search.second.0 - search.band);
            let hi = b.min(first.1).min(search.second.1 + search.band);
            if lo < hi {
                search.visit(i, (lo, hi), 0)?;
            }
        }
        search
            .runs
            .into_iter()
            .map(|(first_range, v)| {
                let (lo, hi) = self.on_second(v);
                let second_range = (lo.max(self.second_range.0), hi.min(self.second_range.1));
                (v.0 < v.1 && second_range.0 < second_range.1).then_some(CurveCurveOverlap {
                    first_range,
                    second_range,
                    same_direction: !self.reversed,
                })
            })
            .collect()
    }
}

impl Search {
    // Enclose B' over the interval extended on both sides, including
    // adjacent spans. The mean velocity belongs to this same ball.
    fn motion(&self, (lo, hi): Range, r: f64, center: Coordinates) -> (Ball, f64) {
        let mut radius: f64 = 0.0;
        let mut acc: f64 = 0.0;
        for s in &self.spans {
            if s.range.1 < lo - r || s.range.0 > hi + r {
                continue;
            }
            let range = (lo - r, hi + r);
            let v = s.bound(&s.velocity, range, s.pad);
            radius = radius.max(norm(sub(v.center, center)) + v.radius);
            let pad = 2.0 * s.pad * s.velocity.len() as f64 / (s.range.1 - s.range.0);
            acc = acc.max(s.bound(&s.acceleration, range, pad).upper());
        }
        (Ball { center, radius }, acc)
    }

    fn visit(&mut self, i: usize, range: Range, depth: usize) -> Option<()> {
        self.left = self.left.checked_sub(1)?;
        let (lo, hi) = range;
        match self.classify(i, range, depth) {
            Slice::Apart => self.separated = true,
            Slice::Within(v) => {
                if let Some((u, w)) = self.runs.last_mut()
                    && u.1 == lo
                {
                    u.1 = hi;
                    w.1 = v.1;
                } else {
                    // An interval without a stationary pair may still
                    // connect runs. Require a proved gap between them.
                    if !self.separated {
                        return None;
                    }
                    self.runs.push((range, v));
                }
                self.separated = false;
            }
            Slice::NoMinimum => (),
            Slice::Split => {
                let mid = lo.midpoint(hi);
                if depth >= 45 || mid <= lo || mid >= hi {
                    return None;
                }
                self.visit(i, (lo, mid), depth + 1)?;
                self.visit(i, (mid, hi), depth + 1)?;
            }
        }
        Some(())
    }

    fn classify(&self, i: usize, range: Range, depth: usize) -> Slice {
        let (lo, hi) = range;
        let s = &self.spans[i];
        let d = s.bound(&s.delta, range, self.rounding);
        let center = s.bound(&s.velocity, range, s.pad).center;
        let (wide, _) = self.motion(range, self.band, center);
        let speed = wide.lower();
        // The projection along center advances by at least speed per
        // parameter. No point on the band edges can be a contact.
        if speed * self.band > self.tol + d.upper() {
            let r = (self.tol + d.upper()) / speed;
            let (v, acc) = self.motion(range, r, center);
            let (a, b) = self.second;
            let low = (a - hi).max(-r);
            let high = (b - lo).min(r);
            if low > high {
                return Slice::Apart;
            }
            // Closest point on the linearized segment, widened for
            // variation in both the displacement and velocity.
            let h = -dot(d.center, center) / dot(center, center);
            let best = h.clamp(low, high);
            if norm(sub(d.center, scaled(center, -best))) > self.tol + d.radius + r * v.radius {
                return Slice::Apart;
            }
            // Strict convexity in v makes every nonempty vertical slice
            // connected. A clamped constant shift witnesses the whole
            // interval, including at a trim. Consecutive witnesses join
            // through their shared slice.
            // At a knot the mapping may rescale the derivative by
            // a positive factor, preserving its sign. Piecewise strict
            // convexity therefore still gives a single interval.
            if v.lower() > 0.0 && v.lower().powi(2) > acc * (d.upper() + r * v.upper()) {
                let start = (lo + best).clamp(a, b);
                let end = (hi + best).clamp(a, b);
                let inside = |x: f64| x.abs() <= r && d.plus(x, v).upper() < self.tol;
                if inside(start - lo) && inside(end - hi) {
                    return Slice::Within((start, end));
                }
                // Refine transition intervals before excluding stationary
                // pairs so the reported ends stay close to the threshold.
                if depth >= 22
                    && lo > self.first.0
                    && hi < self.first.1
                    && (lo - r).max(a) >= s.range.0
                    && (hi + r).min(b) <= s.range.1
                {
                    // A separate component would attain a minimum.
                    // At an interior minimum R.A'=0, pinning h near
                    // the linearized projection. If v is also interior,
                    // R.(B'-A')=0. Bound the latter difference using
                    // D'(u) + h times an average of B''.
                    let dp = s.bound(
                        &derivative(&s.delta, s.range.1 - s.range.0),
                        range,
                        2.0 * s.pad,
                    );
                    let residual = d.plus(h, v);
                    let error = (d.radius + r * v.radius) * norm(center)
                        + self.tol * (v.radius + dp.upper());
                    let dh = error / dot(center, center);
                    if h + dh < low || h - dh > high {
                        return Slice::NoMinimum;
                    }
                    if lo + h - dh > a && hi + h + dh < b {
                        let mut residual = residual;
                        residual.radius += dh * v.upper();
                        let ap = s.bound(
                            &s.acceleration,
                            (lo - r, hi + r),
                            2.0 * s.pad * s.velocity.len() as f64 / (s.range.1 - s.range.0),
                        );
                        let mut slope = dp.plus(h, ap);
                        slope.radius += dh * ap.upper();
                        if dot(residual.center, slope.center).abs() > residual.dot_error(slope) {
                            return Slice::NoMinimum;
                        }
                    }
                }
            }
        }
        Slice::Split
    }
}
