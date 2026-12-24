//! Two lines restricted to parameter ranges: segments, read by where they
//! stay within `tol.confusion` of each other (ADR 0058).
//!
//! The typed line–line solvers decide a pair parallel on the angle alone,
//! against `tol.angular`: a line reaches across the model, so only an
//! angle that keeps it within confusion of a parallel over the model's
//! size makes it one. Two segments reach only their own length, and over
//! it lines a few nanoradians apart stay within confusion of each other:
//! their meeting is the stretch where they do, not the crossing of their
//! carriers, which may lie anywhere beyond the ranges.

use super::closed_form::Ranges;
use super::{CurveBasis, CurveTier};
use crate::base::tier::operations::VectorOperations;
use crate::operations::intersect::results::{CurveCurveHitList, CurveCurveOverlapList};
use crate::operations::intersect::{
    CurveCurveOverlap, GenericCurveCurveHit, GenericCurveCurveIntersection,
};
use crate::{GenericLine, Tolerance};

/// Whether two segments lie along each other: the sine of the angle
/// between their directions turns the shorter one by at most confusion
/// over its length, so its distance to the other's carrier changes by at
/// most confusion from one end to the other. Their meeting is then the
/// stretch where they stay within confusion, wherever their carriers
/// cross. Neither line restricted, nothing is along: two whole lines meet
/// at their crossing.
#[inline]
pub(super) fn lie_along<P: CurveTier>(
    first: &GenericLine<P>,
    second: &GenericLine<P>,
    (first_range, second_range): Ranges,
    tol: Tolerance,
) -> bool {
    let length = |range: Option<(f64, f64)>| range.map_or(f64::INFINITY, |(low, high)| high - low);
    let extent = length(first_range).min(length(second_range));
    if !extent.is_finite() {
        return false;
    }
    let across = first
        .direction()
        .into()
        .component_perpendicular_to(second.direction());
    across.magnitude() <= tol.angular_for_extent(extent)
}

/// Where two segments, at least one of them restricted, stay within
/// `tol.confusion` of each other inside both ranges: one overlap over that
/// stretch, a single hit when it is no longer than confusion or when only
/// their ends come within confusion of each other, or nothing.
///
/// The distance from the first line's point at `s` to the second line is
/// `|offset + s across|`, `across` the first direction's part across the
/// second and `offset` the part of the origins' difference across it. It
/// is within confusion on an interval of `s` in closed form, around the
/// first line's point nearest the second; the second range bounds it
/// through the foot `w.d2 + s b` on the second line. The confusion is
/// shrunk by the rounding of the coordinates the distance is computed
/// from, so each end of the stretch lies within confusion of the other
/// segment as given.
#[cold]
#[inline(never)]
pub(super) fn segments_within_tolerance<P: CurveTier>(
    first: &GenericLine<P>,
    second: &GenericLine<P>,
    (first_range, second_range): Ranges,
    tol: Tolerance,
) -> GenericCurveCurveIntersection<P>
where
    GenericLine<P>: CurveBasis<P>,
{
    let miss = || {
        GenericCurveCurveIntersection::exact(CurveCurveHitList::new(), CurveCurveOverlapList::new())
    };
    let whole = (f64::NEG_INFINITY, f64::INFINITY);
    let (first_range, second_range) = (first_range.unwrap_or(whole), second_range.unwrap_or(whole));
    let along = second.direction().into();
    let difference = first.origin() - second.origin();
    let cosine = first.direction().into().dot(along);
    let across = first
        .direction()
        .into()
        .component_perpendicular_to(second.direction());
    let offset = difference.component_perpendicular_to(second.direction());
    let radius =
        tol.confusion - rounding(first.origin(), second.origin(), first_range, second_range);
    // False for a NaN distance or radius too.
    let within_radius = |distance: f64| distance <= radius;
    let sine_squared = across.dot(across);
    let (nearest, band) = if sine_squared > 0.0 {
        let nearest = -offset.dot(across) / sine_squared;
        let distance = (offset + across * nearest).magnitude();
        if !within_radius(distance) {
            return miss();
        }
        let half = ((radius - distance) * (radius + distance)).sqrt() / sine_squared.sqrt();
        (nearest, (nearest - half, nearest + half))
    } else {
        if !within_radius(offset.magnitude()) {
            return miss();
        }
        (f64::NAN, whole)
    };
    // The parameters on the first line whose foot on the second lies in
    // the second range.
    let foot_at_origin = difference.dot(along);
    let facing = if cosine != 0.0 {
        let (a, b) = (
            (second_range.0 - foot_at_origin) / cosine,
            (second_range.1 - foot_at_origin) / cosine,
        );
        (a.min(b), a.max(b))
    } else if (second_range.0..=second_range.1).contains(&foot_at_origin) {
        whole
    } else {
        return miss();
    };
    let low = band.0.max(first_range.0).max(facing.0);
    let high = band.1.min(first_range.1).min(facing.1);
    if !low.is_finite() || !high.is_finite() {
        return miss();
    }
    let foot = |s: f64| (foot_at_origin + s * cosine).clamp(second_range.0, second_range.1);
    if low > high {
        // End to end, or a gap apart: the ends that face each other, where
        // a rounding alone may part the two sides of a shared vertex.
        let s = (0.5 * (low + high)).clamp(first_range.0, first_range.1);
        let (point, t) = (first.point_at(s), foot(s));
        if !within_radius((point - second.point_at(t)).magnitude()) {
            return miss();
        }
        let mut hits = CurveCurveHitList::new();
        hits.push(GenericCurveCurveHit {
            first_parameter: s,
            point,
            second_parameter: t,
            multiplicity: 1,
        });
        return GenericCurveCurveIntersection::exact(hits, CurveCurveOverlapList::new());
    }
    if high - low <= tol.confusion {
        // Lines have unit speed: the stretch is no longer than confusion.
        let s = if nearest.is_nan() {
            0.5 * (low + high)
        } else {
            nearest.clamp(low, high)
        };
        let mut hits = CurveCurveHitList::new();
        hits.push(GenericCurveCurveHit {
            first_parameter: s,
            point: first.point_at(s),
            second_parameter: foot(s),
            multiplicity: 1,
        });
        return GenericCurveCurveIntersection::exact(hits, CurveCurveOverlapList::new());
    }
    let (start, end) = (foot(low), foot(high));
    let overlap = CurveCurveOverlap {
        first_range: (low, high),
        second_range: (start.min(end), start.max(end)),
        same_direction: cosine > 0.0,
    };
    GenericCurveCurveIntersection::exact(CurveCurveHitList::new(), vec![overlap])
}

/// The rounding of a distance between the segments: 16 roundings of the
/// largest coordinate they are computed from, the lines' origins and the
/// finite ends of the ranges.
fn rounding<P: CurveTier>(
    first_origin: P,
    second_origin: P,
    first_range: (f64, f64),
    second_range: (f64, f64),
) -> f64 {
    let largest = |point: P| {
        let point = point.embedded();
        point.x.abs().max(point.y.abs()).max(point.z.abs())
    };
    let reach = |(low, high): (f64, f64)| {
        [low, high]
            .into_iter()
            .filter(|end| end.is_finite())
            .fold(0.0_f64, |reach, end| reach.max(end.abs()))
    };
    let size = largest(first_origin)
        .max(largest(second_origin))
        .max(reach(first_range))
        .max(reach(second_range));
    16.0 * f64::EPSILON * size
}
