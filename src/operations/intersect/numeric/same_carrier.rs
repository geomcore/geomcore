//! Two B-spline curves tracing one curve (#554): the same spline twice,
//! over two ranges, or the same spline run backwards. Their intersection
//! is the overlap of the two ranges, with the hits where the curve
//! crosses itself away from it, and the result is complete once the
//! subdivision search proves there is nothing else.
//!
//! The test is on the definitions, like the carrier test of two conics,
//! not a search: two polynomial B-splines of one degree whose Bézier
//! pieces over the knot spans match one for one, in the same order or
//! reversed, each control point within a deviation of its match, trace
//! one curve. At corresponding local parameters of two matching pieces
//! the curves differ by `sum B_i(x) (p_i - q_i)`, a convex combination of
//! the differences of the control points, so by at most the deviation.
//!
//! If corresponding parameters fail this test, the shifted search
//! can still prove individual runs in a band around the diagonal.
//! The hull search then uses the width of that band in place of the
//! shared range length to decide which pairs have been covered.
//!
//! The overlap alone does not make the result complete: the curve may
//! pass near itself away from the overlap, as across a loop. The
//! Bézier-hull search runs on the pair as usual, with one more way to
//! settle a pair of pieces near the overlap (see
//! [`SameCarrier::settles_near_the_overlap`]). The pairs it cannot settle
//! that way are settled as in any other search: apart, or holding one
//! crossing the search finds. Should a pair stay unsettled, the
//! shortcut is dropped and the pair goes through the ordinary search.

mod shifted;

use crate::Tolerance;
use crate::geometry::curves::{BSplineCurve, ParametricCurve};
use crate::math::numeric::bernstein::restrict;
use crate::operations::intersect::numeric::bezier_pieces::{
    POINT_ROUNDING, curve_box, dot, largest_coordinate, norm, sub,
};
use crate::operations::intersect::numeric::curve_curve::hits_at_minima;
use crate::operations::intersect::numeric::curve_curve_hull::bspline_curve_curve_on_one_carrier;
use crate::operations::intersect::{Completeness, CurveCurveIntersection, CurveCurveOverlap};
use crate::operations::search_domain::curve_domain;

/// The intersection of `a` and `b` when they trace one curve (see the
/// module documentation): the overlap of their ranges and the hits away
/// from it, complete. `None` when they do not trace one curve, their
/// ranges share no stretch, or the search leaves a pair unsettled.
pub(crate) fn intersect_on_one_carrier<A, B>(
    a: &A,
    b: &B,
    tol: Tolerance,
) -> Option<CurveCurveIntersection>
where
    A: ParametricCurve,
    B: ParametricCurve,
{
    let carrier = SameCarrier::of(a, b, tol)?;
    let (found, completeness) = bspline_curve_curve_on_one_carrier(
        carrier.first,
        curve_domain(a),
        carrier.second,
        curve_domain(b),
        tol,
        &carrier,
    );
    if !completeness.is_complete() {
        return None;
    }
    let overlaps = carrier
        .runs
        .clone()
        .unwrap_or_else(|| vec![carrier.overlap()]);
    let on_the_overlap = |first: f64, second: f64| {
        let within = |x: f64, (low, high): (f64, f64)| (low..=high).contains(&x);
        if carrier.runs.is_some() {
            return (first - carrier.on_first((second, second)).0).abs() <= carrier.band();
        }
        overlaps.iter().any(|overlap| {
            within(first, overlap.first_range) || within(second, overlap.second_range)
        })
    };
    let hits = hits_at_minima(a, b, found, tol)
        .into_iter()
        .filter(|hit| !on_the_overlap(hit.first_parameter, hit.second_parameter))
        .collect();
    Some(CurveCurveIntersection::numeric(
        hits,
        overlaps,
        Completeness::Complete,
    ))
}

/// Two polynomial B-spline curves tracing one curve, and the stretch their
/// ranges share.
pub(crate) struct SameCarrier<'a> {
    first: &'a BSplineCurve,
    second: &'a BSplineCurve,
    /// Whether the second curve runs the other way.
    reversed: bool,
    /// The most the curves differ by at corresponding parameters, the
    /// rounding of the control points included.
    deviation: f64,
    rounding: f64,
    /// The range of the first curve over which the second one's range
    /// lies, `low < high`.
    overlap: (f64, f64),
    /// The second curve's range.
    second_range: (f64, f64),
    /// How near two points must come to meet: `tol.confusion`.
    confusion: f64,
    /// None for a full shared stretch. An empty list proves separation
    /// in the band, still leaving the rest to the hull search.
    runs: Option<Vec<CurveCurveOverlap>>,
}

impl<'a> SameCarrier<'a> {
    /// `a` and `b` when they are polynomial B-splines (or trimmed ones) of
    /// one degree, neither periodic, whose Bézier pieces over the knot
    /// spans match one for one, in the same order or reversed, and
    /// their shared stretch is settled, possibly in separate runs.
    ///
    /// The first control points are compared before the rest: two curves
    /// that do not trace one curve are told apart there at once.
    fn of<A, B>(a: &'a A, b: &'a B, tol: Tolerance) -> Option<Self>
    where
        A: ParametricCurve,
        B: ParametricCurve,
    {
        let (first, second) = (a.as_bspline()?, b.as_bspline()?);
        if first.degree() != second.degree()
            || first.is_rational()
            || second.is_rational()
            || first.is_periodic()
            || second.is_periodic()
            || first.knots().len() != second.knots().len()
        {
            return None;
        }
        let (pieces_first, pieces_second) =
            (first.span_bezier_pieces(), second.span_bezier_pieces());
        let spans = first.knots().len() - 1;
        let width = first.degree() + 1;
        let apart = |x: &[f64; 4], y: &[f64; 4]| norm(sub(euclidean(x), euclidean(y)));
        let matched = |reversed: bool, span: usize, point: usize| {
            if reversed {
                &pieces_second.piece(spans - 1 - span)[width - 1 - point]
            } else {
                &pieces_second.piece(span)[point]
            }
        };
        let start = &pieces_first.piece(0)[0];
        // Screen unrelated pairs before inspecting their spans. The full
        // pole distance bounds the motion test even outside the trims.
        // A cost gate only. Even small tangential shifts can move
        // individual poles by several times the contact tolerance.
        let limit = 32.0 * tol.confusion;
        if apart(start, matched(false, 0, 0)) > limit && apart(start, matched(true, 0, 0)) > limit {
            return None;
        }
        let rounding = POINT_ROUNDING
            * largest_coordinate(&curve_box(first)).max(largest_coordinate(&curve_box(second)));
        let allowed = tol.confusion - rounding;
        let try_direction = |reversed: bool| {
            let mut carrier = SameCarrier {
                first,
                second,
                reversed,
                deviation: rounding,
                rounding,
                overlap: a.bounds(),
                second_range: b.bounds(),
                confusion: tol.confusion,
                runs: None,
            };
            let (low, high) = carrier.on_first(carrier.second_range);
            carrier.overlap = (carrier.overlap.0.max(low), carrier.overlap.1.min(high));
            if carrier.overlap.0 >= carrier.overlap.1 || allowed <= 0.0 {
                return None;
            }
            let mut shifted = false;
            for (span, knots) in first.knots().windows(2).enumerate() {
                let piece = pieces_first.piece(span);
                let difference = |(i, x): (usize, &[f64; 4])| {
                    sub(euclidean(x), euclidean(matched(reversed, span, i)))
                };
                let deviation = piece
                    .iter()
                    .enumerate()
                    .map(difference)
                    .map(norm)
                    .fold(0.0, f64::max);
                if deviation > limit {
                    return None;
                }
                carrier.deviation = carrier.deviation.max(deviation + rounding);
                if shifted || deviation <= allowed {
                    continue;
                }
                let low = carrier.overlap.0.max(knots[0]);
                let high = carrier.overlap.1.min(knots[1]);
                if low < high {
                    let local = |u| (u - knots[0]) / (knots[1] - knots[0]);
                    let mut delta: Vec<_> = piece.iter().enumerate().map(difference).collect();
                    restrict(&mut delta, local(low), local(high));
                    if !within_confusion(&delta, allowed, 8) {
                        shifted = true;
                    }
                }
            }
            if shifted {
                carrier.runs = Some(carrier.shifted_runs(a.bounds())?);
            }
            Some(carrier)
        };
        try_direction(false).or_else(|| try_direction(true))
    }

    /// The overlap of the two ranges, on both curves.
    fn overlap(&self) -> CurveCurveOverlap {
        let (low, high) = self.on_second(self.overlap);
        let (range_low, range_high) = self.second_range;
        CurveCurveOverlap {
            first_range: self.overlap,
            second_range: (low.max(range_low), high.min(range_high)),
            same_direction: !self.reversed,
        }
    }

    /// The second curve's range `range` on the first curve, low end
    /// first.
    fn on_first(&self, (low, high): (f64, f64)) -> (f64, f64) {
        let map = |x| corresponding(self.second.knots(), self.first.knots(), self.reversed, x);
        ordered(map(low), map(high))
    }

    /// The first curve's range `range` on the second curve, low end
    /// first.
    fn on_second(&self, (low, high): (f64, f64)) -> (f64, f64) {
        let map = |x| corresponding(self.first.knots(), self.second.knots(), self.reversed, x);
        ordered(map(low), map(high))
    }

    /// Whether a pair of pieces, the first curve's over `first_range` and
    /// the second's over `second_range`, with the Euclidean control
    /// points `first` and `second`, is settled by the overlap: whatever
    /// the curves share inside the pair lies on the overlap.
    ///
    /// Let `I` be the first range and `J` the second range on the first
    /// curve. The first curve's tangents over `I` are positive
    /// combinations of the consecutive differences of its control points
    /// over `I`, and over `J` of those of its control points over `J`, which
    /// stand within the deviation of the second curve's, so their
    /// differences within twice the deviation. If some direction `d` has a
    /// positive product with all of them, the first curve moves along `d`
    /// at least at the speed `m` over `I` and over `J`: `degree / length`
    /// times the least product. A point of the second curve within
    /// confusion of the first curve's point at `u` in `I` lies within the
    /// deviation of the first curve's point at some `w` in `J`, so the two
    /// points of the first curve are at most `confusion + deviation` apart.
    /// Where `I` and `J` meet, the first curve moves along `d` from `u` to
    /// `w`, so `m |u - w|` is at most that. Where a gap `g` parts them, it
    /// crosses the gap less than its chord `c` back along `d`, the distance
    /// from its point at the end of one range to that at the start of the
    /// other, taken from their control points, so `m (|u - w| - g) - c` is
    /// at most that. Either way `|u - w|` is shorter than the overlap
    /// when `m (length - g)` exceeds `confusion + deviation + c`. `u` lies
    /// in the first range and `w` in the second, both on the first curve,
    /// which on either side of the overlap lie on opposite sides of it, the
    /// length of the overlap apart: one of them is on the overlap.
    pub(crate) fn settles_near_the_overlap(
        &self,
        first: &[[f64; 3]],
        second: &[[f64; 3]],
        first_range: (f64, f64),
        second_range: (f64, f64),
    ) -> bool {
        let on_first = self.on_first(second_range);
        // The second piece's control points at its low and high ends on
        // the first curve.
        let (second_low, second_high) = if self.reversed {
            (second[second.len() - 1], second[0])
        } else {
            (second[0], second[second.len() - 1])
        };
        let (gap, chord) = if first_range.1 < on_first.0 {
            (
                on_first.0 - first_range.1,
                norm(sub(second_low, first[first.len() - 1])),
            )
        } else if on_first.1 < first_range.0 {
            (first_range.0 - on_first.1, norm(sub(first[0], second_high)))
        } else {
            (0.0, 0.0)
        };
        let differences = |points: &[[f64; 3]], sign: f64| -> Vec<[f64; 3]> {
            points
                .windows(2)
                .map(|w| sub(w[1], w[0]).map(|c| sign * c))
                .collect()
        };
        let sign = if self.reversed { -1.0 } else { 1.0 };
        let (along_first, along_second) = (differences(first, 1.0), differences(second, sign));
        let chord_sum = along_first
            .iter()
            .chain(&along_second)
            .fold([0.0; 3], |sum, d| {
                [sum[0] + d[0], sum[1] + d[1], sum[2] + d[2]]
            });
        let length = norm(chord_sum);
        if !(length > 0.0 && length.is_finite()) {
            return false;
        }
        let direction = chord_sum.map(|c| c / length);
        let least = |along: &[[f64; 3]]| {
            along
                .iter()
                .map(|d| dot(*d, direction))
                .fold(f64::INFINITY, f64::min)
        };
        let least_first = least(&along_first) - 2.0 * self.rounding;
        let least_second = least(&along_second) - 2.0 * self.deviation;
        if !(least_first > 0.0 && least_second > 0.0) {
            return false;
        }
        let degree = self.first.degree() as f64;
        let speed = (degree * least_first / (first_range.1 - first_range.0))
            .min(degree * least_second / (on_first.1 - on_first.0));
        let gap_chord = if gap > 0.0 {
            chord + self.deviation + self.rounding
        } else {
            0.0
        };
        let length = if self.runs.is_some() {
            self.band()
        } else {
            self.overlap.1 - self.overlap.0
        };
        speed * (length - gap) > self.confusion + self.deviation + gap_chord
    }
}

/// The Euclidean point of the homogeneous control point `x`.
fn euclidean(x: &[f64; 4]) -> [f64; 3] {
    [x[0] / x[3], x[1] / x[3], x[2] / x[3]]
}

/// `(x, y)` with the lower one first.
fn ordered(x: f64, y: f64) -> (f64, f64) {
    (x.min(y), x.max(y))
}

/// The parameter on the curve with the distinct knots `to` of the point at
/// `x` on the curve with the distinct knots `from`, the knot spans
/// matching one for one, reversed if `reversed`, each mapped linearly
/// onto its match. A knot maps onto its matching knot exactly.
fn corresponding(from: &[f64], to: &[f64], reversed: bool, x: f64) -> f64 {
    let spans = from.len() - 1;
    let span = from.partition_point(|&k| k <= x).clamp(1, spans) - 1;
    let (low, high) = (from[span], from[span + 1]);
    let fraction = (x - low) / (high - low);
    let (start, end) = if reversed {
        (to[spans - span], to[spans - span - 1])
    } else {
        (to[span], to[span + 1])
    };
    if fraction <= 0.0 {
        start
    } else if fraction >= 1.0 {
        end
    } else {
        start + fraction * (end - start)
    }
}

/// A Bézier difference stays inside the tolerance ball if its control
/// polygon does. Its endpoints lie on the curve. Subdivide only when
/// interior poles protrude, falling back to the ordinary search on doubt.
fn within_confusion(delta: &[[f64; 3]], allowed: f64, depth: usize) -> bool {
    if delta.iter().all(|&p| norm(p) <= allowed) {
        return true;
    }
    if depth == 0 || norm(delta[0]) > allowed || norm(delta[delta.len() - 1]) > allowed {
        return false;
    }
    [(0.0, 0.5), (0.5, 1.0)].into_iter().all(|(low, high)| {
        let mut half = delta.to_vec();
        restrict(&mut half, low, high);
        within_confusion(&half, allowed, depth - 1)
    })
}
