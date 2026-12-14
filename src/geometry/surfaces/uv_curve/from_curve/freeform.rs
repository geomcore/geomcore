//! The closed-form UV curves of the iso-curves of a B-spline or Bézier
//! surface (#537).
//!
//! A curve that runs along an iso-curve of the surface, its parameter
//! affine in the free one, has a [`Line2D`] for UV curve: `u = constant`
//! run along `v`, or `v = constant` run along `u`. The surface's own
//! `u_iso` and `v_iso` are such curves, and so is a straight ruling of a
//! surface of degree 1 in one direction.
//!
//! The curve is recognized over a bounded range of its parameter: its
//! ends and middle are inverted on the surface, the middle gives the
//! constant coordinate and the ends the free one, and the line found is
//! checked against the curve at samples spread over the range. An end on
//! the seam of a closed surface may invert to either bound, and an arc
//! across the seam of a periodic surface to the far side of it, so the
//! free coordinate is also tried at the other bound and a period away.
//! A curve that leaves the iso-curve, or runs along it in a parameter
//! that is not affine in the surface's, as a circle on a rational surface
//! does, is [`Curve3DToUvError::NotAnalytic`].

use super::Curve3DToUvError;
use crate::geometry::curves::{
    BSplineCurve2D, Curve, Curve2D, Line2D, ParametricCurve, ParametricCurve2D,
};
use crate::geometry::surfaces::{BSplineSurface, ParametricSurface};
use crate::{Point, Point2D, Tolerance};

/// The fractions of the range at which the line found is checked against
/// the curve.
const SAMPLE_FRACTIONS: [f64; 7] = [0.0, 0.13, 0.31, 0.5, 0.67, 0.86, 1.0];

/// The UV curve of `curve` over `range` on `surface` when it runs along
/// an iso-curve: a [`Line2D`] when the curve runs at unit speed in the
/// free coordinate, as the surface's own iso-curves do, and the straight
/// [`BSplineCurve2D`] of degree 1 over the range at any other speed.
/// [`Curve3DToUvError::NotAnalytic`] otherwise, and on an unbounded or
/// empty range.
pub(super) fn iso_curve(
    surface: &BSplineSurface,
    curve: &Curve,
    (start, end): (f64, f64),
    tol: Tolerance,
) -> Result<Curve2D, Curve3DToUvError> {
    if !(start.is_finite() && end.is_finite() && start != end) {
        return Err(Curve3DToUvError::NotAnalytic);
    }
    let params = SAMPLE_FRACTIONS.map(|fraction| start + fraction * (end - start));
    let points = params.map(|t| curve.point_at(t));
    let [first, middle, last] =
        [points[0], points[3], points[6]].map(|point| surface.parameters_of(point, tol));
    let traces = |uv_curve: &Curve2D| {
        params.iter().zip(&points).all(|(&t, &point)| {
            let uv = uv_curve.point_at(t);
            close(surface.point_at(uv.x, uv.y), point, tol)
        })
    };
    // Along v at the middle's u, then along u at the middle's v.
    let along_v = free_ends(surface.v_bounds(), surface.v_period(), first.1, last.1, tol)
        .map(|(from, to)| (Point2D::new(middle.0, from), Point2D::new(middle.0, to)));
    let along_u = free_ends(surface.u_bounds(), surface.u_period(), first.0, last.0, tol)
        .map(|(from, to)| (Point2D::new(from, middle.1), Point2D::new(to, middle.1)));
    along_v
        .chain(along_u)
        .flat_map(|ends| straight_images(ends, (start, end)))
        .find(traces)
        .ok_or(Curve3DToUvError::NotAnalytic)
}

/// The straight UV curves from `from` at `start` to `to` at `end`: the
/// unit-speed [`Line2D`] through `from` along `to - from`, then the
/// [`BSplineCurve2D`] of degree 1 that runs from one to the other over the
/// range.
fn straight_images(
    (from, to): (Point2D, Point2D),
    (start, end): (f64, f64),
) -> impl Iterator<Item = Curve2D> {
    let line = (to - from).normalized().and_then(|direction| {
        let direction = direction * (end - start).signum();
        Line2D::new(from - start * direction, direction).ok()
    });
    let (low, high, first, last) = if start < end {
        (start, end, from, to)
    } else {
        (end, start, to, from)
    };
    let segment = (from != to)
        .then(|| BSplineCurve2D::new(1, vec![first, last], vec![low, high], vec![2, 2], false).ok())
        .flatten();
    line.map(Curve2D::Line)
        .into_iter()
        .chain(segment.map(Curve2D::BSpline))
}

/// The pairs of free coordinates to try for the ends `from` and `to`:
/// as inverted, then with an end on a bound moved to the other bound,
/// then with `to` a period away. An end counts as on a bound within the
/// parametric tolerance.
fn free_ends(
    (low, high): (f64, f64),
    period: Option<f64>,
    from: f64,
    to: f64,
    tol: Tolerance,
) -> impl Iterator<Item = (f64, f64)> {
    let other_bound = move |x: f64| {
        if (x - low).abs() <= tol.parametric {
            Some(high)
        } else if (x - high).abs() <= tol.parametric {
            Some(low)
        } else {
            None
        }
    };
    let moved_from = other_bound(from).map(|from| (from, to));
    let moved_to = other_bound(to).map(|to| (from, to));
    let moved_both = other_bound(from).zip(other_bound(to));
    let periods = period
        .into_iter()
        .flat_map(move |p| [(from, to + p), (from, to - p)]);
    std::iter::once((from, to))
        .chain(moved_from)
        .chain(moved_to)
        .chain(moved_both)
        .chain(periods)
}

/// Whether two points are the same within the confusion distance, or a
/// few ulps of the coordinates where those are larger, as the on-surface
/// check measures.
fn close(point: Point, other: Point, tol: Tolerance) -> bool {
    let coordinate = other.x.abs().max(other.y.abs()).max(other.z.abs());
    point.distance(other) <= tol.confusion.max(16.0 * f64::EPSILON * coordinate)
}
