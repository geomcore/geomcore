//! The intersection of trimmed surfaces: the bases are intersected, by a
//! closed form or by a march held to the box of the trimmed sides, and
//! the result is clipped to each side's parameter ranges (ADR 0039). A
//! curve meets a trimmed surface the same way: the curve is intersected
//! with the basis, a hit kept when its parameters lie in the ranges and
//! an overlap clipped as a curve of two surfaces is.
//!
//! A curve is clipped through its curve in the parameters of each trimmed
//! side: where that curve crosses a side of the parameter rectangle, or a
//! copy of it shifted by periods, the curve is cut, and each piece is kept
//! when its middle lies in the rectangle. A curve with no curve in
//! parameters, or whose curve in parameters strays from it by more than
//! the confusion distance, is cut where it crosses the planes holding the
//! sides of the rectangle on an elementary surface; on any other surface it
//! is mapped within a deviation, and one that cannot be mapped, as a curve
//! lingering at a cone's apex, is cut where samples of it leave the
//! rectangle instead.

use crate::geometry::curves::{
    BSplineCurve2D, Curve, Curve2D, Line2D, ParametricCurve, ParametricCurve2D, RangeOperations,
    TrimmedCurve, TrimmedCurve2D,
};
use crate::geometry::surfaces::uv_curve::from_curve::{OnSurfaceCheck, meridian_arc_to_uv};
use crate::geometry::surfaces::{ElementarySurface, ParametricSurface, Plane, Restriction};
use crate::math::parameter_range::{ParameterRange, whole_turns};
use crate::operations::intersect::results::{
    CurveSurfaceIntersection, CurveSurfaceOverlap, IntersectionCurve, SurfaceSurfaceIntersection,
};
use crate::operations::intersect::routing::{
    CurveOperand, Intersect, SurfaceOperand, route_within,
};
use crate::{
    BoundingBox, CurveSurfaceHit, HasBoundingBox, Point2D, Tolerance, TrimmedSurface, Vector,
    Vector2D, curve_3d_to_uv_within,
};
use plane_cone::plane_cone_over_patches;
use shared_boundary::{Shared, shared, shared_by_turned_rectangles};
use touching_border::{add_border_contact, add_touching_borders, reach_beside};

mod plane_cone;
mod shared_boundary;
mod touching_border;

/// How much the march's box grows past the trimmed sides' box, as a
/// fraction of its diagonal: a branch is traced a little past the ranges,
/// so the clipping, not the march, decides where it ends.
const MARCH_BOX_MARGIN: f64 = 0.01;

/// The samples per side of a parameter rectangle tested on the other
/// rectangle when two trimmed surfaces lie on one surface.
const OVERLAP_SAMPLES: usize = 9;

/// The samples along a curve that cannot be mapped to parameters, where it
/// is cut as it enters or leaves a rectangle.
const FALLBACK_SAMPLES: usize = 64;

/// One operand of a surface pair as the clipping reads it: `None` when
/// untrimmed, else its restriction and the box of the patch.
type Side<'s> = Option<(Restriction<'s>, Option<BoundingBox>)>;

/// Intersects `a` and `b`, each restricted to the ranges of its side when
/// that side is trimmed.
#[inline]
pub(super) fn route_restricted<A: SurfaceOperand, B: SurfaceOperand>(
    a: &A,
    first: Side<'_>,
    b: &B,
    second: Side<'_>,
    tol: Tolerance,
) -> SurfaceSurfaceIntersection {
    let boxes = [
        first.and_then(|side| side.1),
        second.and_then(|side| side.1),
    ];
    let within = match boxes {
        [Some(one), Some(other)] => match one.enlarged(tol.confusion).intersection(other) {
            Some(both) => Some(both),
            // The patches lie in boxes farther apart than the confusion
            // distance: they cannot meet.
            None => return SurfaceSurfaceIntersection::exact(Vec::new(), Vec::new(), false),
        },
        [one, other] => one.or(other),
    };
    let within = within.map(|bounds| {
        bounds.enlarged(MARCH_BOX_MARGIN * bounds.diagonal().magnitude() + tol.confusion)
    });
    let sides = [first.map(|side| side.0), second.map(|side| side.0)];
    // A plane through a cone's apex is judged over the patches, not over
    // the cone's reference reach (ADR 0062).
    let on_bases = plane_cone_over_patches(
        (a.surface_basis().into(), sides[0]),
        (b.surface_basis().into(), sides[1]),
        tol,
    )
    .map(|section| section.with_exact_uv_curves(a, b, tol))
    .unwrap_or_else(|| route_within(a, b, within.as_ref(), tol));
    let mut overlap_missed = false;
    let result = on_bases.restricted(|curves, contact_points, coincident| {
        *curves = std::mem::take(curves)
            .into_iter()
            .flat_map(|piece| clipped(piece, sides, within, None, tol))
            .collect();
        for piece in curves.iter_mut() {
            with_meridian_uv_curves(piece, a, b, tol);
        }
        contact_points.retain(|&point| {
            sides
                .iter()
                .flatten()
                .all(|side| side.holds_point(point, tol))
        });
        if !*coincident {
            add_touching_borders(curves, [a, b], sides, within, tol);
        }
        if let [Some(one), Some(other)] = sides
            && *coincident
        {
            match shared(&one, &other, tol)
                .or_else(|| shared_by_turned_rectangles(&one, &other, tol))
            {
                Some(Shared::Area) => {}
                Some(Shared::Boundary(boundary)) => {
                    *coincident = false;
                    curves.extend(boundary.edges);
                    contact_points.extend(boundary.corners);
                }
                None => {
                    *coincident = rectangles_overlap(&one, &other, tol);
                    overlap_missed = !*coincident;
                }
            }
        }
    });
    // Samples that find no overlap do not prove there is none.
    if overlap_missed {
        result.into_sampled()
    } else {
        result
    }
}

/// Clips `on_basis`, the intersection of `curve` with the basis of
/// `face`, to the face's ranges. A hit is kept when its surface parameters
/// lie in the ranges, within the confusion distance in space past an end,
/// and reports their representative there: on a face across the seam of a
/// periodic direction, shifted by a period. An overlap, a stretch of the
/// curve on the basis, is cut as a curve of two surfaces is (see
/// [`clipped`]) into its pieces inside the ranges, and a point where it only
/// touches them, as a segment ending on an edge does, is a hit. A hit just
/// past the ranges, where the curve still passes within confusion of the
/// face's border, is moved there (see [`add_border_contact`]).
pub(super) fn clip_to_face<C: CurveOperand, S: ParametricSurface + HasBoundingBox>(
    on_basis: CurveSurfaceIntersection,
    curve: &C,
    face: &TrimmedSurface<S>,
    tol: Tolerance,
) -> CurveSurfaceIntersection {
    let side = face.restriction();
    on_basis.restricted(|hits, overlaps| {
        let mut beside = Vec::new();
        *hits = hits
            .iter()
            .filter_map(
                |&hit| match side.representative_or_distance(hit.surface_parameters, tol) {
                    Ok(surface_parameters) => Some(CurveSurfaceHit {
                        surface_parameters,
                        ..hit
                    }),
                    Err(past) => {
                        let reach = reach_beside((&hit, past), curve, &side, tol);
                        beside.extend(reach.map(|reach| (hit, reach)));
                        None
                    }
                },
            )
            .collect();
        for hit in beside {
            add_border_contact(hits, hit, curve, &side, tol);
        }
        if overlaps.is_empty() {
            return;
        }
        let unbounded = overlaps.iter().any(|overlap| {
            !(overlap.curve_range.0.is_finite() && overlap.curve_range.1.is_finite())
        });
        let within = if unbounded { face.bounding_box() } else { None };
        let curve = curve.untrimmed_curve();
        let mut touches = Vec::new();
        *overlaps = std::mem::take(overlaps)
            .into_iter()
            .flat_map(|overlap| {
                let stretch = IntersectionCurve {
                    curve: curve.clone(),
                    first_uv_curve: None,
                    second_uv_curve: None,
                    tangent: false,
                    deviation: 0.0,
                    parameter_range: overlap.curve_range,
                };
                clipped(stretch, [Some(side), None], within, Some(&mut touches), tol)
            })
            .map(|piece| CurveSurfaceOverlap {
                curve_range: piece.parameter_range,
            })
            .collect();
        overlaps.sort_by(|a, b| a.curve_range.0.total_cmp(&b.curve_range.0));
        if touches.is_empty() {
            return;
        }
        for curve_parameter in touches {
            let point = curve.point_at(curve_parameter);
            let on_basis = side.basis.parameters_of(point, tol);
            let Some(surface_parameters) = side.representative(on_basis, tol) else {
                continue;
            };
            if hits
                .iter()
                .all(|hit| hit.point.distance(point) > tol.confusion)
            {
                hits.push(CurveSurfaceHit {
                    curve_parameter,
                    surface_parameters,
                    point,
                    multiplicity: 1,
                });
            }
        }
        hits.sort_by(|a, b| a.curve_parameter.total_cmp(&b.curve_parameter));
    })
}

/// Gives `piece` its curves in the parameters of a sphere where it is an
/// arc of a meridian from pole to pole. A whole meridian runs through the
/// poles and has no curve in the sphere's parameters, so the intersection
/// of the bases left them out, but a piece of it clipped between the poles
/// has one (#313).
fn with_meridian_uv_curves(
    piece: &mut IntersectionCurve,
    first: &impl ParametricSurface,
    second: &impl ParametricSurface,
    tol: Tolerance,
) {
    let (curve, range) = (&piece.curve, piece.parameter_range);
    let meridian = |surface: &dyn ParametricSurface| {
        meridian_arc_to_uv(surface, curve, range, tol, OnSurfaceCheck::Skipped).ok()
    };
    if piece.first_uv_curve.is_none() {
        piece.first_uv_curve = meridian(first);
    }
    if piece.second_uv_curve.is_none() {
        piece.second_uv_curve = meridian(second);
    }
}

/// The pieces of `piece` inside the ranges of both sides, longer than
/// confusion in space. The parameters where the curve only touches the
/// ranges, by one point or by a piece shorter than that, are added to
/// `touches` when the caller asks for them.
fn clipped(
    piece: IntersectionCurve,
    sides: [Option<Restriction<'_>>; 2],
    within: Option<BoundingBox>,
    touches: Option<&mut Vec<f64>>,
    tol: Tolerance,
) -> Vec<IntersectionCurve> {
    let Some(range) = bounded_range(&piece.curve, piece.parameter_range, within) else {
        // An unbounded curve with no box to bound it in: no trimmed side
        // has a box, which a trimmed elementary or swept surface always
        // has. The curve is kept whole.
        return vec![piece];
    };
    let mut cuts = vec![range.0, range.1];
    let mut tests = [Test::Unrestricted, Test::Unrestricted];
    for (index, side) in sides.iter().enumerate() {
        let Some(side) = side else { continue };
        let stored = if index == 0 {
            &piece.first_uv_curve
        } else {
            &piece.second_uv_curve
        };
        // A fit that strays from the curve by more than the confusion
        // distance, as a march's fit in the parameters of a surface whose
        // parameters turn fast along a straight cut, would cut the curve
        // away from the boundary: the curve is mapped instead (#314), or on
        // an elementary surface cut through the planes of the sides (#509).
        let stored = stored.clone().filter(|_| piece.deviation <= tol.confusion);
        if stored.is_none()
            && let Some(basis) = side.basis.as_elementary()
            && plane_cuts(&piece.curve, range, &basis, side, tol, &mut cuts)
        {
            tests[index] = Test::Point(*side);
            continue;
        }
        let uv_curve = stored.or_else(|| mapped(side.basis, &piece.curve, range, tol));
        tests[index] = match uv_curve {
            Some(uv_curve) => {
                uv_cuts(&uv_curve, range, side, tol, &mut cuts);
                Test::Uv(*side, uv_curve)
            }
            None => {
                sampled_cuts(&piece.curve, range, side, tol, &mut cuts);
                Test::Point(*side)
            }
        };
    }
    cuts.retain(|cut| (range.0..=range.1).contains(cut));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|later, earlier| *later - *earlier <= tol.parametric);
    let mut kept: Vec<(f64, f64)> = Vec::new();
    for window in cuts.windows(2) {
        let (start, end) = (window[0], window[1]);
        let middle = 0.5 * (start + end);
        if !tests
            .iter()
            .all(|test| test.holds(&piece.curve, middle, tol))
        {
            continue;
        }
        match kept.last_mut() {
            Some(last) if last.1 == start => last.1 = end,
            _ => kept.push((start, end)),
        }
    }
    if let Some(period) = piece.curve.period()
        && kept.len() >= 2
        // The range of an intersection is computed, so a whole period is
        // whole within the tolerance.
        && (ParameterRange {
            first: range.0,
            last: range.1,
            period: Some(period),
        })
        .spans_whole_period_within(tol)
        && kept[0].0 == range.0
        && kept[kept.len() - 1].1 == range.1
    {
        // The curve is cut on both sides of its seam: the pieces meeting
        // there are one piece, its range running past the period.
        let first = kept.remove(0);
        let last = kept.len() - 1;
        kept[last].1 = first.1 + period;
    }
    kept.retain(|&interval| spatial_length(&piece.curve, interval) > tol.confusion);
    if let Some(touches) = touches {
        let apart = |one: f64, other: f64| {
            piece
                .curve
                .point_at(one)
                .distance(piece.curve.point_at(other))
                > tol.confusion
        };
        for &cut in &cuts {
            let on_a_piece = kept.iter().any(|&(start, end)| {
                (start..=end).contains(&cut) || !apart(cut, start) || !apart(cut, end)
            });
            if !on_a_piece
                && touches.iter().all(|&touch| apart(cut, touch))
                && tests.iter().all(|test| test.holds(&piece.curve, cut, tol))
            {
                touches.push(cut);
            }
        }
    }
    kept.into_iter()
        .map(|parameter_range| {
            let mut kept = IntersectionCurve {
                parameter_range,
                ..piece.clone()
            };
            if parameter_range.1 > range.1 {
                // Across the seam: the curves in parameters run on past it.
                for uv_curve in [&mut kept.first_uv_curve, &mut kept.second_uv_curve]
                    .into_iter()
                    .flatten()
                {
                    if let Some(turned) = over_a_second_turn(uv_curve) {
                        *uv_curve = turned;
                    }
                }
            }
            kept
        })
        .collect()
}

/// The curve in parameters of a closed loop, `uv_curve`, followed by
/// itself moved on by a turn: by its range in parameter, and in value by
/// how far it moves over the turn (nothing, or a period of a surface the
/// loop runs around). A piece across the loop's start then has its curve
/// in parameters over its whole range. `None` where `uv_curve` holds past
/// its range already, a line or a periodic curve, or is a rational or
/// unclamped B-spline, which no fit of a loop gives.
fn over_a_second_turn(uv_curve: &Curve2D) -> Option<Curve2D> {
    let Curve2D::BSpline(curve) = uv_curve else {
        return None;
    };
    let degree = curve.degree();
    let (poles, knots, multiplicities) = (curve.poles(), curve.knots(), curve.multiplicities());
    let last = knots.len() - 1;
    let clamped = |multiplicity: u32| multiplicity as usize == degree + 1;
    if curve.period().is_some()
        || curve.is_rational()
        || !clamped(multiplicities[0])
        || !clamped(multiplicities[last])
    {
        return None;
    }
    let turn = knots[last] - knots[0];
    let shift = poles[poles.len() - 1] - poles[0];
    let mut joined_poles = poles.to_vec();
    joined_poles.extend(poles[1..].iter().map(|&pole| pole + shift));
    let mut joined_knots = knots.to_vec();
    joined_knots.extend(knots[1..].iter().map(|&knot| knot + turn));
    let mut joined_multiplicities = multiplicities.to_vec();
    joined_multiplicities[last] = degree as u32;
    joined_multiplicities.extend_from_slice(&multiplicities[1..]);
    BSplineCurve2D::from_parts(
        degree,
        joined_poles,
        None,
        joined_knots,
        joined_multiplicities,
        false,
    )
    .ok()
    .map(Curve2D::BSpline)
}

/// How a piece of a curve is tested against one side's ranges.
enum Test<'s> {
    /// The side is not trimmed.
    Unrestricted,
    /// Through the curve in the side's parameters.
    Uv(Restriction<'s>, Curve2D),
    /// Through the parameters of the curve's point.
    Point(Restriction<'s>),
}

impl Test<'_> {
    /// Whether the curve's point at `parameter` lies in the side's ranges.
    fn holds(&self, curve: &Curve, parameter: f64, tol: Tolerance) -> bool {
        match self {
            Test::Unrestricted => true,
            Test::Uv(side, uv_curve) => {
                let uv = uv_curve.point_at(parameter);
                side.holds((uv.x, uv.y), tol)
            }
            Test::Point(side) => side.holds_point(curve.point_at(parameter), tol),
        }
    }
}

/// `range` with each infinite end replaced by a parameter past which the
/// curve stays outside `within`, found by doubling (see [`left_for_good`]).
/// `None` when an end is infinite and there is no box, or the doubling
/// never leaves it.
fn bounded_range(
    curve: &Curve,
    range: (f64, f64),
    within: Option<BoundingBox>,
) -> Option<(f64, f64)> {
    if range.0.is_finite() && range.1.is_finite() {
        return Some(range);
    }
    let bounds = within?;
    let anchor = if range.0.is_finite() {
        range.0
    } else if range.1.is_finite() {
        range.1
    } else {
        0.0
    };
    let leaving = |direction: f64| {
        let mut step = 1.0;
        for _ in 0..1100 {
            let parameter = anchor + direction * step;
            if left_for_good(curve, parameter, direction, &bounds) {
                return Some(parameter);
            }
            step *= 2.0;
            if !step.is_finite() {
                break;
            }
        }
        None
    };
    let start = if range.0.is_finite() {
        range.0
    } else {
        leaving(-1.0)?
    };
    let end = if range.1.is_finite() {
        range.1
    } else {
        leaving(1.0)?
    };
    Some((start, end))
}

/// Whether `curve`, a line, parabola or hyperbola, followed from
/// `parameter` in `direction` (1 or -1), never comes back to `bounds`:
/// along one axis it is past a side, moves away from it and does not bend
/// back. A coordinate of these curves that moves away without bending back
/// goes on doing both. Moving away from the center of the box is not
/// enough: a line does so beside a long box it has yet to enter.
fn left_for_good(curve: &Curve, parameter: f64, direction: f64, bounds: &BoundingBox) -> bool {
    let (point, first, second) = curve.second_derivatives(parameter);
    let (low, high) = (bounds.min_corner(), bounds.max_corner());
    let past = |value: f64, low: f64, high: f64, speed: f64, bend: f64| {
        (value > high && speed > 0.0 && bend >= 0.0) || (value < low && speed < 0.0 && bend <= 0.0)
    };
    past(point.x, low.x, high.x, direction * first.x, second.x)
        || past(point.y, low.y, high.y, direction * first.y, second.y)
        || past(point.z, low.z, high.z, direction * first.z, second.z)
}

/// The curve in `basis`'s parameters over `range`, mapped within a tenth
/// of the confusion distance: `None` when it cannot be mapped.
fn mapped(
    basis: &dyn ParametricSurface,
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerance,
) -> Option<Curve2D> {
    let piece = TrimmedCurve::new(curve.clone(), range.0, range.1).ok()?;
    let approximation = curve_3d_to_uv_within(basis, &piece, 0.1 * tol.confusion, tol).ok()?;
    Some(approximation.into_curve().into())
}

/// Adds to `cuts` the parameters where `curve` over `range` crosses a
/// plane holding a side of the rectangle of `side` on `basis`, an
/// elementary surface, and returns whether it could. The sides at `u` are
/// half-planes through the axis of a surface of revolution, and lines on a
/// plane; the sides at `v` are circles normal to the axis, lines on a
/// plane, and on a torus two circles sharing a plane. The curve is cut at
/// each crossing of these planes and at the ends of a stretch in one, which
/// holds every crossing of a side, closed form for a conic, with no curve in
/// parameters to map: through a pole, along the seam, or as a curve in
/// parameters with no exact form (#509). A plane also holds the other
/// half-plane of a meridian, or a second circle of a torus, and a pole is a
/// side where the curve only touches it: the cuts there are extra, and the
/// test at the middle of each piece decides it.
fn plane_cuts(
    curve: &Curve,
    range: (f64, f64),
    basis: &ElementarySurface,
    side: &Restriction<'_>,
    tol: Tolerance,
    cuts: &mut Vec<f64>,
) -> bool {
    let frame = match basis {
        ElementarySurface::Plane(plane) => plane.frame(),
        ElementarySurface::Cylinder(cylinder) => cylinder.frame(),
        ElementarySurface::Cone(cone) => cone.frame(),
        ElementarySurface::Sphere(sphere) => sphere.frame(),
        ElementarySurface::Torus(torus) => torus.frame(),
    };
    let (x, y, z) = (
        Vector::from(frame.x_direction()),
        Vector::from(frame.y_direction()),
        Vector::from(frame.z_direction()),
    );
    let flat = matches!(basis, ElementarySurface::Plane(_));
    let Ok(piece) = TrimmedCurve::new(curve.clone(), range.0, range.1) else {
        return false;
    };
    let ends = [
        (true, side.u_range.0),
        (true, side.u_range.1),
        (false, side.v_range.0),
        (false, side.v_range.1),
    ];
    for (along_u, value) in ends {
        let (through, normal) = match (along_u, flat) {
            (true, true) => (basis.point_at(value, 0.0), x),
            (false, true) => (basis.point_at(0.0, value), y),
            (true, false) => (
                basis.point_at(value, 0.0),
                y * value.cos() - x * value.sin(),
            ),
            (false, false) => (basis.point_at(0.0, value), z),
        };
        let Ok(plane) = Plane::new(through, normal) else {
            return false;
        };
        let found = piece.intersect(&plane, tol);
        cuts.extend(found.hits().iter().map(|hit| hit.curve_parameter));
        cuts.extend(
            found
                .overlaps()
                .iter()
                .flat_map(|overlap| [overlap.curve_range.0, overlap.curve_range.1]),
        );
    }
    true
}

/// Adds to `cuts` the parameters where `uv_curve` over `range` meets a
/// side of the rectangle of `side`, or of a copy of it shifted by periods:
/// the crossings, and the ends of a stretch along a side.
fn uv_cuts(
    uv_curve: &Curve2D,
    range: (f64, f64),
    side: &Restriction<'_>,
    tol: Tolerance,
    cuts: &mut Vec<f64>,
) {
    let Ok(piece) = TrimmedCurve2D::new(uv_curve.clone(), range.0, range.1) else {
        return;
    };
    let extent = uv_curve.range_box(range.0, range.1);
    let (low, high) = (extent.min_corner(), extent.max_corner());
    let directions = [
        (true, side.u_range, side.basis.u_period(), (low.x, high.x)),
        (false, side.v_range, side.basis.v_period(), (low.y, high.y)),
    ];
    let mut values = Vec::new();
    for (along_u, ends, period, (lowest, highest)) in directions {
        if period.is_some_and(|period| ends.1 - ends.0 >= period) {
            // A whole period: every value is in the range, so the curve
            // never leaves it this way. Its lines are the seam, where the
            // pieces either side would only be joined again.
            continue;
        }
        values.clear();
        for end in [ends.0, ends.1] {
            match period {
                Some(period) => {
                    let first = whole_turns(lowest, end, period) as i64;
                    let last = ((highest - end) / period).ceil() as i64;
                    values.extend((first..=last).map(|copy| end + copy as f64 * period));
                }
                None => values.push(end),
            }
        }
        // A line farther than confusion from the curve's box cannot meet
        // the curve, and a copy of one end may be the other.
        values.retain(|&value| lowest - value <= tol.confusion && value - highest <= tol.confusion);
        values.sort_by(f64::total_cmp);
        values.dedup();
        for &value in &values {
            let line = if along_u {
                Line2D::new(Point2D::new(value, 0.0), Vector2D::Y)
            } else {
                Line2D::new(Point2D::new(0.0, value), Vector2D::X)
            };
            let Ok(line) = line else { continue };
            let found = piece.intersect(&line, tol);
            cuts.extend(found.hits().iter().map(|hit| hit.first_parameter));
            cuts.extend(
                found
                    .overlaps()
                    .iter()
                    .flat_map(|overlap| [overlap.first_range.0, overlap.first_range.1]),
            );
        }
    }
}

/// Adds to `cuts` the parameters where `curve` over `range` enters or
/// leaves the ranges of `side`, found between samples that disagree and
/// refined by bisection.
fn sampled_cuts(
    curve: &Curve,
    range: (f64, f64),
    side: &Restriction<'_>,
    tol: Tolerance,
    cuts: &mut Vec<f64>,
) {
    let holds = |parameter: f64| side.holds_point(curve.point_at(parameter), tol);
    let at = |index: usize| range.0 + (range.1 - range.0) * index as f64 / FALLBACK_SAMPLES as f64;
    let mut previous = holds(range.0);
    for index in 1..=FALLBACK_SAMPLES {
        let current = holds(at(index));
        if current != previous {
            let (mut inside, mut outside) = if previous {
                (at(index - 1), at(index))
            } else {
                (at(index), at(index - 1))
            };
            while (outside - inside).abs() > tol.parametric {
                let middle = 0.5 * (inside + outside);
                if holds(middle) {
                    inside = middle;
                } else {
                    outside = middle;
                }
            }
            cuts.push(inside);
        }
        previous = current;
    }
}

/// The length in space of `curve` over `interval`, along eight chords.
fn spatial_length(curve: &Curve, (start, end): (f64, f64)) -> f64 {
    let point = |index: u32| curve.point_at(start + (end - start) * f64::from(index) / 8.0);
    (1..=8)
        .map(|index| point(index).distance(point(index - 1)))
        .sum()
}

/// Whether the rectangles of two restrictions of one surface overlap: a
/// sample of either lies in the other.
fn rectangles_overlap(one: &Restriction<'_>, other: &Restriction<'_>, tol: Tolerance) -> bool {
    let samples_in = |sampled: &Restriction<'_>, tested: &Restriction<'_>| {
        let ((u0, u1), (v0, v1)) = (sampled.u_range, sampled.v_range);
        let fraction = |index: usize| index as f64 / (OVERLAP_SAMPLES - 1) as f64;
        (0..OVERLAP_SAMPLES).any(|i| {
            (0..OVERLAP_SAMPLES).any(|j| {
                let u = u0 + (u1 - u0) * fraction(i);
                let v = v0 + (v1 - v0) * fraction(j);
                tested.holds_point(sampled.basis.point_at(u, v), tol)
            })
        })
    };
    samples_in(one, other) || samples_in(other, one)
}

/// Reads a trimmed surface as a routed side: its restriction and box.
#[inline]
pub(super) fn trimmed<S: ParametricSurface + HasBoundingBox>(
    surface: &TrimmedSurface<S>,
) -> Side<'_> {
    Some((surface.restriction(), surface.bounding_box()))
}
