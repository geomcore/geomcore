//! A closed-form hit of two restricted curves read back on the curves
//! (ADR 0058): a hit point must lie within confusion of both curves at its
//! parameters, inside both ranges.
//!
//! The closed forms solve one curve against the other's equation, and a
//! near-tangent contact merges its roots at a critical point of that
//! equation: not where the curves come nearest, so its point can stand
//! more than confusion from the other curve, and its parameter past a
//! range end though the curves stay within confusion inside the range.
//! Such a hit is moved to where the curves come nearest about it inside
//! both ranges, and kept only when they are within confusion there.

use super::{CurveBasis, CurveTier};
use crate::Tolerance;
use crate::base::tier::operations::VectorOperations;
use crate::math::parameter_range::{nearest_end, representative};
use crate::operations::intersect::GenericCurveCurveHit;

/// The most halvings of the golden-section search: its bracket shrinks by
/// `0.618` per step, so 80 steps take a bracket the size of the curve's
/// range down to rounding.
const GOLDEN_STEPS: u32 = 80;

/// The most doublings of the step that brackets the nearest point.
const BRACKET_STEPS: u32 = 64;

/// The confusion a hit point is held to: `tol.confusion`, and no less than
/// 16 roundings of its largest coordinate, below which its distance to a
/// curve is not resolved.
#[inline]
pub(super) fn point_confusion<P: CurveTier>(point: P, tol: Tolerance) -> f64 {
    let point = point.embedded();
    let largest = point.x.abs().max(point.y.abs()).max(point.z.abs());
    tol.confusion.max(16.0 * f64::EPSILON * largest)
}

/// Whether `point` lies within confusion of both curves' points at the
/// hit's parameters.
#[inline]
pub(super) fn lies_on_both<P: CurveTier>(
    point: P,
    on_first: P,
    on_second: P,
    tol: Tolerance,
) -> bool {
    let confusion = point_confusion(point, tol);
    point.distance(on_first) <= confusion && point.distance(on_second) <= confusion
}

/// `parameter` in `range`: its representative there, else the nearest
/// end.
fn into_range(parameter: f64, range: (f64, f64), period: Option<f64>) -> f64 {
    representative(parameter, range, period)
        .unwrap_or_else(|| nearest_end(parameter, range, period))
}

/// The hit at `start` on the first curve moved to where the curves come
/// nearest about it inside both ranges: the first curve's parameter in
/// `first_range`, the second's the foot of its point in `second_range`.
/// `None` when they stay farther than confusion apart there.
///
/// The distance from the first curve's point to the second curve's foot
/// is searched from `start` (taken into the range) outwards, by steps
/// doubling from a confusion's length, until it grows again or the range
/// ends; golden-section search then finds its least value in that bracket.
/// The search stops early wherever the distance is within a millionth of
/// confusion: a crossing.
#[cold]
#[inline(never)]
pub(super) fn settled_hit<P: CurveTier, A: CurveBasis<P>, B: CurveBasis<P>>(
    start: f64,
    multiplicity: u32,
    (first, first_range): (&A, (f64, f64)),
    (second, second_range): (&B, (f64, f64)),
    tol: Tolerance,
) -> Option<GenericCurveCurveHit<P>> {
    let (first_period, second_period) = (first.cycle_length(), second.cycle_length());
    let foot = |s: f64| {
        let point = first.point_at(s);
        let t = into_range(
            second.foot_parameter(point, tol),
            second_range,
            second_period,
        );
        (point.distance(second.point_at(t)), t, point)
    };
    let found = |s: f64, (_, t, point): (f64, f64, P)| GenericCurveCurveHit {
        first_parameter: s,
        point,
        second_parameter: t,
        multiplicity,
    };
    let within = |(distance, _, point): (f64, f64, P)| distance <= point_confusion(point, tol);
    let crossing = 1e-6 * tol.confusion;
    let start = into_range(start, first_range, first_period);
    let at_start = foot(start);
    if at_start.0 <= crossing {
        return Some(found(start, at_start));
    }
    // A step of about a confusion's length along the first curve.
    let speed = first.speed(start);
    let mut step = if speed > 0.0 {
        tol.confusion / speed
    } else {
        tol.confusion
    };
    let (low, high) = first_range;
    let clamp = |s: f64| s.clamp(low, high);
    let (before, after) = (foot(clamp(start - step)), foot(clamp(start + step)));
    // False when either distance is NaN, which ends the search.
    let closer = |distance: f64, than: f64| distance < than;
    let direction = if before.0 < after.0 { -1.0 } else { 1.0 };
    // Bracket the least distance: `inner` is the best point so far,
    // `outer` the first one past it where the distance grows again.
    let (mut previous, mut inner, mut best) = (clamp(start - direction * step), start, at_start);
    let mut outer = start;
    for _ in 0..BRACKET_STEPS {
        let next = clamp(inner + direction * step);
        let at_next = foot(next);
        if !closer(at_next.0, best.0) {
            outer = next;
            break;
        }
        (previous, inner, best) = (inner, next, at_next);
        outer = next;
        if best.0 <= crossing || next == low || next == high {
            break;
        }
        step *= 2.0;
    }
    if best.0 > crossing && outer != inner {
        // Golden-section search between `previous` and `outer`, around
        // `inner`.
        let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut a, mut b) = if previous < outer {
            (previous, outer)
        } else {
            (outer, previous)
        };
        let mut x = b - ratio * (b - a);
        let mut y = a + ratio * (b - a);
        let (mut at_x, mut at_y) = (foot(x), foot(y));
        for _ in 0..GOLDEN_STEPS {
            if at_x.0 < best.0 {
                (inner, best) = (x, at_x);
            }
            if at_y.0 < best.0 {
                (inner, best) = (y, at_y);
            }
            if best.0 <= crossing || (b - a) * speed <= crossing {
                break;
            }
            if at_x.0 < at_y.0 {
                (b, y, at_y) = (y, x, at_x);
                x = b - ratio * (b - a);
                at_x = foot(x);
            } else {
                (a, x, at_x) = (x, y, at_y);
                y = a + ratio * (b - a);
                at_y = foot(y);
            }
        }
    }
    within(best).then(|| found(inner, best))
}

/// How far past its range end, in its parameter, a closed curve's
/// crossing is tested for shallowness, in radians. Curves that stay within
/// confusion of each other over more than a tenth of a radian of a closed
/// conic are near-coincident: those of one kind are read on their distance
/// first (ADR 0060).
const SHALLOW_TURN: f64 = 0.1;

/// The sine of the largest angle a crossing may make and still be shallow:
/// the curves stay within confusion of each other over 16 confusions about
/// it. A steeper crossing past a range end is kept only within confusion
/// of the end along the curve, as before.
const SHALLOW_SINE: f64 = 0.125;

/// Whether curves crossing at `first(found)`, `second(found_second)` past
/// the given range ends (`None` for a curve inside its range) cross so
/// shallowly that they may stay within confusion of each other back to
/// those ends: the sine of their angle, at most [`SHALLOW_SINE`], times
/// the farther excess, measured along the curves, is within confusion. A closed curve's crossing more
/// than [`SHALLOW_TURN`] past its range is not; the tangents are read only
/// for the others.
#[inline(never)]
pub(super) fn shallow_past_range<P: CurveTier, A: CurveBasis<P>, B: CurveBasis<P>>(
    (first, found, first_range): (&A, f64, Option<(f64, f64)>),
    (second, found_second, second_range): (&B, f64, Option<(f64, f64)>),
    tol: Tolerance,
) -> bool {
    // How far `parameter` lies past the nearer end of `range`, round the
    // period of a closed curve; `None` past [`SHALLOW_TURN`] on one.
    let excess = |parameter: f64, range: Option<(f64, f64)>, period: Option<f64>| {
        let Some((low, high)) = range else {
            return Some(0.0);
        };
        match period {
            Some(period) => {
                let shifted = parameter - low;
                let shifted = shifted - period * (shifted / period).floor();
                let past = (shifted - (high - low)).min(period - shifted);
                (past <= SHALLOW_TURN).then_some(past)
            }
            None => Some((low - parameter).max(parameter - high).max(0.0)),
        }
    };
    let (Some(excess_first), Some(excess_second)) = (
        excess(found, first_range, first.cycle_length()),
        excess(found_second, second_range, second.cycle_length()),
    ) else {
        return false;
    };
    let (along, along_second) = (
        first.first_derivative(found),
        second.first_derivative(found_second),
    );
    let (speed, speed_second) = (along.magnitude(), along_second.magnitude());
    let cosine = along.dot(along_second) / (speed * speed_second);
    let sine = (1.0 - cosine * cosine).max(0.0).sqrt();
    sine <= SHALLOW_SINE
        && (excess_first * speed).max(excess_second * speed_second) * sine <= tol.confusion
}
