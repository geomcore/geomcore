//! Two conics of one kind that run within a few confusions of each other,
//! restricted to parameter ranges: read by where they stay within
//! `tol.confusion` of each other (ADR 0060).
//!
//! The closed forms decide two conics the same curve when their origins,
//! axes and sizes agree, each within its own tolerance. Their effects add
//! up, so a pair that passes can part by more than confusion, and a pair
//! that just fails runs within confusion over a stretch where the section
//! between them, nearly zero everywhere, has no roots to resolve. A pair
//! whose distance is bounded by a few confusions over the first range is
//! read instead on that distance: an overlap over each stretch where the
//! curves stay within confusion of each other inside both ranges, or a hit
//! where the stretch is no longer than confusion.

use super::closed_form::Ranges;
use super::{CurveBasis, CurveTier};
use crate::base::pole::PolePoint;
use crate::base::tier::operations::VectorOperations;
use crate::geometry::curves::{
    Circle, Circle2D, Ellipse, Ellipse2D, Hyperbola, Hyperbola2D, Line, Line2D, Parabola,
    Parabola2D,
};
use crate::math::parameter_range::{nearest_end, representative};
use crate::operations::intersect::numeric::embedding_2d::ToSpace;
use crate::operations::intersect::results::{CurveCurveHitList, CurveCurveOverlapList};
use crate::operations::intersect::{
    Conic, ConicShape, CurveCurveOverlap, GenericCurveCurveHit, GenericCurveCurveIntersection,
};
use crate::{Frame, Point, Tolerance, Vector};

/// How many confusions apart two conics may be bounded over the first
/// range and still be read on their distance. Near-coincident edges of an
/// imported model part by a few confusions, but the bound compares points
/// at the same parameter: far from its vertex, an open conic's point moves
/// along the curve with its size, by up to a hundred times its distance
/// from the other. Conics farther apart cross at angles the section
/// resolves.
const NEAR: f64 = 256.0;

/// The fraction of confusion within which two conics are bounded apart
/// for their common range to be mapped as for one curve: the mapping reads
/// each curve's ends on the other by inverting its equation, which moves
/// along the curve by about as much as the curves stand apart.
const COINCIDENT: f64 = 1e-3;

/// How many samples of the first range the distance is read at.
const SAMPLES: usize = 64;

/// The most halvings that place a stretch's end.
const BISECTIONS: u32 = 64;

/// The most halvings of the golden-section search for a dip.
const GOLDEN_STEPS: u32 = 80;

/// A curve as a conic in space: its origin, and its frame and shape;
/// `None` for a line.
pub(crate) trait ConicCarrier {
    /// The conic's origin (its centre, or its apex), a 2D conic's at
    /// `z = 0`.
    fn origin_in_space(&self) -> Option<Point>;

    /// The conic's frame and shape, a 2D conic's at `z = 0`.
    fn carrier(&self) -> Option<(Frame, ConicShape)>;
}

macro_rules! conic_carrier {
    (space: $($curve:ty => $origin:ident),*) => {$(
        impl ConicCarrier for $curve {
            #[inline]
            fn origin_in_space(&self) -> Option<Point> {
                Some(self.$origin())
            }

            #[inline]
            fn carrier(&self) -> Option<(Frame, ConicShape)> {
                Some((Conic::frame(self), Conic::shape(self)))
            }
        }
    )*};
    (plane: $($curve:ty => $origin:ident),*) => {$(
        impl ConicCarrier for $curve {
            #[inline]
            fn origin_in_space(&self) -> Option<Point> {
                Some(self.$origin().embedded())
            }

            #[inline]
            fn carrier(&self) -> Option<(Frame, ConicShape)> {
                self.to_space().carrier()
            }
        }
    )*};
    (line: $($curve:ty),*) => {$(
        impl ConicCarrier for $curve {
            #[inline]
            fn origin_in_space(&self) -> Option<Point> {
                None
            }

            #[inline]
            fn carrier(&self) -> Option<(Frame, ConicShape)> {
                None
            }
        }
    )*};
}

conic_carrier!(space: Circle => center, Ellipse => center, Parabola => apex, Hyperbola => center);
conic_carrier!(
    plane: Circle2D => center,
    Ellipse2D => center,
    Parabola2D => apex,
    Hyperbola2D => center
);
conic_carrier!(line: Line, Line2D);

/// The meeting of two conics, at least one restricted, that run within
/// [`NEAR`] confusions of each other over a bounded range: read on their
/// distance (see [`stretches_within_confusion`]), or as coincident over
/// their common range where that bound is within [`COINCIDENT`] of
/// confusion. `None` for any other pair, which the closed form answers.
#[inline]
pub(super) fn near_coincident<P, A, B>(
    first: &A,
    second: &B,
    ranges: Ranges,
    tol: Tolerance,
) -> Option<GenericCurveCurveIntersection<P>>
where
    P: CurveTier,
    A: CurveBasis<P> + ConicCarrier,
    B: CurveBasis<P> + ConicCarrier,
{
    if ranges == (None, None) {
        return None;
    }
    let (first_origin, second_origin) = (first.origin_in_space()?, second.origin_in_space()?);
    let origins_apart = first_origin.distance(second_origin);
    if origins_apart.is_nan() || origins_apart > NEAR * tol.confusion {
        return None;
    }
    let (first_carrier, second_carrier) = (first.carrier()?, second.carrier()?);
    near_coincident_carriers(
        (first, first_carrier),
        (second, second_carrier),
        ranges,
        tol,
    )
}

/// [`near_coincident`] past its first test, out of line.
#[cold]
#[inline(never)]
fn near_coincident_carriers<P, A, B>(
    (first, first_carrier): (&A, (Frame, ConicShape)),
    (second, second_carrier): (&B, (Frame, ConicShape)),
    (first_range, second_range): Ranges,
    tol: Tolerance,
) -> Option<GenericCurveCurveIntersection<P>>
where
    P: CurveTier,
    A: CurveBasis<P>,
    B: CurveBasis<P>,
{
    let first_range = first_range.unwrap_or(first.range());
    let second_range = second_range.unwrap_or(second.range());
    let bounded = |(low, high): (f64, f64)| low.is_finite() && high.is_finite();
    // Read along a bounded range: the first's, else the second's.
    let swap = !bounded(first_range);
    if swap && !bounded(second_range) {
        return None;
    }
    let (along, along_range, other) = if swap {
        (second_carrier, second_range, first_carrier)
    } else {
        (first_carrier, first_range, second_carrier)
    };
    let bound = distance_bound(along, along_range, other);
    if bound.is_nan() || bound > NEAR * tol.confusion {
        return None;
    }
    let read = |within_bound: bool| {
        if swap {
            stretches_within_confusion((second, second_range), (first, first_range), tol).swapped()
        } else if within_bound {
            super::exact_family::curves_coincide(
                first,
                second,
                (Some(first_range), Some(second_range)),
                tol,
            )
        } else {
            stretches_within_confusion((first, first_range), (second, second_range), tol)
        }
    };
    Some(read(bound <= COINCIDENT * tol.confusion))
}

/// A bound on the distance from the conic `first`, over `range`, to the
/// conic `second`: its point at each parameter against the second's point
/// at the same parameter, their frames aligned, infinite for conics of
/// different kinds or with axes opening apart. A circle's frame turns in
/// its plane onto the other's.
fn distance_bound(
    (first, first_shape): (Frame, ConicShape),
    (low, high): (f64, f64),
    (second, second_shape): (Frame, ConicShape),
) -> f64 {
    let offset = (first.origin() - second.origin()).magnitude();
    let (x1, y1) = (first.x_direction().vector(), first.y_direction().vector());
    let (mut x2, mut y2) = (second.x_direction().vector(), second.y_direction().vector());
    // The second's axes turned onto the first's in its plane, a circle's
    // turned to any angle, the others' a half turn or mirrored.
    let align = |x2: &mut Vector, y2: &mut Vector, round: bool| {
        if round {
            let normal = second.z_direction();
            let along = x1.component_perpendicular_to(normal);
            let length = along.magnitude();
            if length > 0.0 {
                *x2 = along * (1.0 / length);
                *y2 = normal.vector().cross(*x2);
            }
        }
        if y2.dot(y1) < 0.0 {
            *y2 = -*y2;
        }
    };
    let reach = low.abs().max(high.abs());
    match (first_shape, second_shape) {
        (ConicShape::Ellipse { a: a1, b: b1 }, ConicShape::Ellipse { a: a2, b: b2 }) => {
            if a1 == b1 && a2 != b2 {
                // A circle against an ellipse: compare from the ellipse.
                return distance_bound(
                    (second, second_shape),
                    (0.0, std::f64::consts::TAU),
                    (first, first_shape),
                );
            }
            if a2 != b2 && x1.dot(x2) < 0.0 {
                (x2, y2) = (-x2, -y2);
            }
            align(&mut x2, &mut y2, a2 == b2);
            offset
                + (x1 * a1 - x2 * a2)
                    .magnitude()
                    .hypot((y1 * b1 - y2 * b2).magnitude())
        }
        (ConicShape::Parabola { focal: f1 }, ConicShape::Parabola { focal: f2 }) => {
            if x1.dot(x2) <= 0.0 {
                return f64::INFINITY;
            }
            align(&mut x2, &mut y2, false);
            let opening = (x1 * (0.25 / f1) - x2 * (0.25 / f2)).magnitude();
            offset + reach * reach * opening + reach * (y1 - y2).magnitude()
        }
        (ConicShape::Hyperbola { a: a1, b: b1 }, ConicShape::Hyperbola { a: a2, b: b2 }) => {
            if x1.dot(x2) <= 0.0 {
                return f64::INFINITY;
            }
            align(&mut x2, &mut y2, false);
            offset
                + reach.cosh() * (x1 * a1 - x2 * a2).magnitude()
                + reach.sinh() * (y1 * b1 - y2 * b2).magnitude()
        }
        _ => f64::INFINITY,
    }
}

/// `parameter` in `range`: its representative there, else the nearest
/// end.
fn into_range(parameter: f64, range: (f64, f64), period: Option<f64>) -> f64 {
    representative(parameter, range, period)
        .unwrap_or_else(|| nearest_end(parameter, range, period))
}

/// Where `first` over `first_range` stays within confusion of `second`
/// over `second_range`: an overlap over each such stretch, its second
/// range the feet of its ends, or one hit at the curves' nearest point in
/// a stretch no longer than confusion.
///
/// The distance from the first curve's point to its foot on the second,
/// taken into the second range, is read at [`SAMPLES`] even steps of the
/// first range and halfway between each two read within confusion. A
/// stretch starts and ends where the distance crosses confusion, bisected
/// between the samples on either side; a sample nearer than its
/// neighbours, beyond confusion, is searched for a dip below it by golden
/// section. A stretch also ends where the foot jumps across the second
/// range, at the seam of a closed second curve. The confusion is shrunk by
/// the rounding of the coordinates, so the stretch lies within confusion
/// as given.
#[cold]
#[inline(never)]
pub(super) fn stretches_within_confusion<P, A, B>(
    (first, (low, high)): (&A, (f64, f64)),
    (second, second_range): (&B, (f64, f64)),
    tol: Tolerance,
) -> GenericCurveCurveIntersection<P>
where
    P: CurveTier,
    A: CurveBasis<P>,
    B: CurveBasis<P>,
{
    let period = second.cycle_length();
    let largest = |point: P| {
        let point = point.embedded();
        point.x.abs().max(point.y.abs()).max(point.z.abs())
    };
    // The distance at `s`, the foot's parameter, and whether it is within
    // confusion.
    let gap = |s: f64| {
        let point = first.point_at(s);
        let t = into_range(second.foot_parameter(point, tol), second_range, period);
        let distance = point.distance(second.point_at(t));
        let limit = tol.confusion - 16.0 * f64::EPSILON * largest(point);
        (distance, t, distance <= limit)
    };
    // Whether the foot jumps between two parameters of the first curve:
    // more than half the second range, at a seam.
    let width = second_range.1 - second_range.0;
    let jumps = |t: f64, u: f64| (t - u).abs() > 0.5 * width;
    // The boundary between `inside` (within confusion) and `outside`.
    let boundary = |mut inside: f64, mut outside: f64| {
        for _ in 0..BISECTIONS {
            let middle = 0.5 * (inside + outside);
            if middle == inside || middle == outside {
                break;
            }
            if gap(middle).2 {
                inside = middle;
            } else {
                outside = middle;
            }
        }
        inside
    };
    // The parameter where the foot jumps between `before` and `after`,
    // whose feet are `t` and `u`: the last before the jump.
    let seam = |mut before: f64, mut after: f64, t: f64| {
        for _ in 0..BISECTIONS {
            let middle = 0.5 * (before + after);
            if middle == before || middle == after {
                break;
            }
            if jumps(gap(middle).1, t) {
                after = middle;
            } else {
                before = middle;
            }
        }
        (before, after)
    };
    let step = (high - low) / SAMPLES as f64;
    let at = |k: usize| {
        if k == SAMPLES {
            high
        } else {
            low + step * k as f64
        }
    };
    let samples: Vec<(f64, (f64, f64, bool))> =
        (0..=SAMPLES).map(|k| (at(k), gap(at(k)))).collect();
    // The stretches within confusion, on the first curve.
    let mut stretches: Vec<(f64, f64)> = Vec::new();
    let mut start: Option<f64> = None;
    for k in 0..=SAMPLES {
        let (s, (_, t, within)) = samples[k];
        match (start, within) {
            (None, true) => {
                start = Some(if k == 0 {
                    s
                } else {
                    boundary(s, samples[k - 1].0)
                });
            }
            (Some(open), false) => {
                stretches.push((open, boundary(samples[k - 1].0, s)));
                start = None;
            }
            (Some(open), true) => {
                // Between two samples within confusion: a bump beyond it
                // halfway, or a jump of the foot at the second's seam.
                let previous = samples[k - 1];
                let middle = 0.5 * (previous.0 + s);
                let (_, middle_foot, middle_within) = gap(middle);
                if !middle_within {
                    stretches.push((open, boundary(previous.0, middle)));
                    start = Some(boundary(s, middle));
                } else if jumps(previous.1.1, t) || jumps(previous.1.1, middle_foot) {
                    let (before, after) = seam(previous.0, s, previous.1.1);
                    stretches.push((open, before));
                    start = Some(after);
                }
            }
            (None, false) => {
                // A dip between the neighbours.
                let nearer = |j: usize| samples[j].1.0 > samples[k].1.0;
                let dip = (k == 0 || nearer(k - 1)) && (k == SAMPLES || nearer(k + 1));
                if dip {
                    let (a, b) = (at(k.saturating_sub(1)), at((k + 1).min(SAMPLES)));
                    if let Some(found) = dip_within(&gap, a, b) {
                        let left = if found == a { a } else { boundary(found, a) };
                        let right = if found == b { b } else { boundary(found, b) };
                        stretches.push((left, right));
                    }
                }
            }
        }
    }
    if let Some(open) = start {
        stretches.push((open, high));
    }
    stretches.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut hits = CurveCurveHitList::new();
    let mut overlaps = CurveCurveOverlapList::new();
    for (from, to) in stretches {
        let length = first.point_at(from).distance(first.point_at(to))
            + first
                .point_at(0.5 * (from + to))
                .distance(first.point_at(to));
        if length <= tol.confusion || to <= from {
            let nearest = dip_within(&gap, from, to).unwrap_or(from);
            let (_, t, _) = gap(nearest);
            hits.push(GenericCurveCurveHit {
                first_parameter: nearest,
                point: first.point_at(nearest),
                second_parameter: t,
                multiplicity: 2,
            });
            continue;
        }
        // The direction from the tangents halfway; an end whose foot lies
        // at the second's seam may read at the other end of its range,
        // against that direction, and is moved there.
        let middle = 0.5 * (from + to);
        let forward = first
            .first_derivative(middle)
            .dot(second.first_derivative(gap(middle).1))
            >= 0.0;
        let (mut t, mut u) = (gap(from).1, gap(to).1);
        if period.is_some() && forward == (u < t) {
            let (start, end) = second_range;
            match (forward, u - start <= end - t, end - u <= t - start) {
                (true, true, _) => u = end,
                (true, false, _) => t = start,
                (false, _, true) => u = start,
                (false, _, false) => t = end,
            }
        }
        overlaps.push(CurveCurveOverlap {
            first_range: (from, to),
            second_range: (t.min(u), t.max(u)),
            same_direction: forward,
        });
    }
    GenericCurveCurveIntersection::exact(hits, overlaps)
}

/// The parameter in `[a, b]` where `gap` is least, by golden-section
/// search, when the distance there is within confusion; `None` otherwise.
fn dip_within(gap: &impl Fn(f64) -> (f64, f64, bool), a: f64, b: f64) -> Option<f64> {
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut a, mut b) = (a, b);
    let mut x = b - ratio * (b - a);
    let mut y = a + ratio * (b - a);
    let (mut at_x, mut at_y) = (gap(x).0, gap(y).0);
    for _ in 0..GOLDEN_STEPS {
        if b - a <= 0.0 || (b - a).is_nan() || x <= a || y >= b {
            break;
        }
        if at_x < at_y {
            (b, y, at_y) = (y, x, at_x);
            x = b - ratio * (b - a);
            at_x = gap(x).0;
        } else {
            (a, x, at_x) = (x, y, at_y);
            y = a + ratio * (b - a);
            at_y = gap(y).0;
        }
    }
    [a, x, y, b]
        .into_iter()
        .filter(|&s| gap(s).2)
        .min_by(|&s, &u| gap(s).0.total_cmp(&gap(u).0))
}
