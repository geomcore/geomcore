//! The borders of trimmed surfaces that another shape touches (#598, #599,
//! ADR 0039): two faces joined along an edge meet there, and so do a face
//! and a curve ending on its edge, wherever their carriers cross.
//!
//! Two carriers within confusion of each other along an edge cross beside
//! it, not on it: at a small angle, or tangent and entering each other by
//! less than confusion, as far as a millimetre away on a part a metre
//! across. That crossing may lie off one of the faces, and clipping drops
//! it. Each border of a face is therefore read against the other surface:
//! the stretches of it within confusion of the other face are contacts,
//! unless a curve already found runs along them.

use super::clipped;
use crate::geometry::curves::{ParametricCurve, PointExtrema, TrimmedCurve};
use crate::geometry::surfaces::uv_curve::from_curve::{OnSurfaceCheck, checked_curve_3d_to_uv};
use crate::geometry::surfaces::{ElementarySurface, ParametricSurface, Restriction, Surface};
use crate::operations::intersect::exact::near_section::BandSurface;
use crate::operations::intersect::results::{CurveSurfaceHitList, IntersectionCurve};
use crate::operations::intersect::routing::{CurveOperand, Intersect};
use crate::{BoundingBox, CurveSurfaceHit, Point, Tolerance};

/// How far from the other surface the ends and the middle of a border may
/// lie, in confusions, for the border to be read against it: farther, no
/// more than a small part of it could lie within confusion.
const NEAR: f64 = 64.0;

/// The points of a border, as fractions of its range, tested against a
/// curve already found.
const SAMPLES: [f64; 5] = [0.0, 1.0, 0.5, 0.25, 0.75];

/// The points of a border tested on a surface with no closed form.
const FREEFORM_SAMPLES: usize = 17;

/// Adds to `curves`, the curves `bases` meet along clipped to `sides`, the
/// stretches of each side's border within confusion of the other surface
/// where no curve found runs, and drops each curve that only ran beside
/// such a stretch.
pub(super) fn add_touching_borders(
    curves: &mut Vec<IntersectionCurve>,
    bases: [&dyn ParametricSurface; 2],
    sides: [Option<Restriction<'_>>; 2],
    within: Option<BoundingBox>,
    tol: Tolerance,
) {
    for (own, side) in sides.iter().enumerate() {
        let Some(side) = side else { continue };
        let other = bases[1 - own];
        let near = |(u, v): (f64, f64)| {
            distance_to(other, side.basis.point_at(u, v), tol) <= NEAR * tol.confusion
        };
        // Every border runs from the lower corner or to the upper one: two
        // distances settle the common case, no border on the other surface.
        let lower = near((side.u_range.0, side.v_range.0));
        let upper = near((side.u_range.1, side.v_range.1));
        if !lower && !upper {
            continue;
        }
        for (border, from_lower) in side.borders() {
            let (first, last) = border.running;
            let corner_near = if from_lower { lower } else { upper };
            let far_end = if from_lower { last } else { first };
            if !(corner_near && near(border.at(far_end)) && near(border.at(0.5 * (first + last)))) {
                continue;
            }
            let Some(curve) = border.curve(side.basis, tol) else {
                continue;
            };
            if curves
                .iter()
                .any(|found| runs_along(&curve, found, bases, tol))
            {
                continue;
            }
            for (start, end) in stretches_on(&curve, other, tol) {
                add_stretch(
                    curves,
                    (own, border.uv_line().into()),
                    (&curve, (start, end)),
                    bases,
                    sides,
                    within,
                    tol,
                );
            }
        }
    }
}

/// Adds the pieces of `curve` over `range`, a stretch of the border of the
/// surface `own` on the other surface, that lie on the other patch.
fn add_stretch(
    curves: &mut Vec<IntersectionCurve>,
    (own, own_uv_line): (usize, crate::Curve2D),
    (curve, parameter_range): (&TrimmedCurve, (f64, f64)),
    bases: [&dyn ParametricSurface; 2],
    sides: [Option<Restriction<'_>>; 2],
    within: Option<BoundingBox>,
    tol: Tolerance,
) {
    let other = bases[1 - own];
    let other_uv_curve =
        checked_curve_3d_to_uv(other, curve.basis(), tol, OnSurfaceCheck::Skipped).ok();
    let mut uv_curves = [Some(own_uv_line), other_uv_curve];
    if own == 1 {
        uv_curves.swap(0, 1);
    }
    let [first_uv_curve, second_uv_curve] = uv_curves;
    let deviation = SAMPLES
        .map(|fraction| along(parameter_range, fraction))
        .into_iter()
        .map(|t| distance_to(other, curve.point_at(t), tol))
        .fold(0.0, f64::max);
    let stretch = IntersectionCurve {
        curve: curve.basis().clone(),
        first_uv_curve,
        second_uv_curve,
        tangent: true,
        deviation,
        parameter_range,
    };
    // The border is its own patch's: only the other one clips it.
    let mut clipping = sides;
    clipping[own] = None;
    for piece in clipped(stretch, clipping, within, None, tol) {
        let Some(border) = piece_of(&piece) else {
            continue;
        };
        if curves
            .iter()
            .any(|found| runs_along(&border, found, bases, tol))
        {
            continue;
        }
        curves.retain(|found| {
            !piece_of(found).is_some_and(|found| runs_along(&found, &piece, bases, tol))
        });
        curves.push(piece);
    }
}

/// The parameter at `fraction` of `range`.
fn along((start, end): (f64, f64), fraction: f64) -> f64 {
    start + fraction * (end - start)
}

/// The distance from `point` to `surface`, not snapped to zero within
/// confusion: closed form on an elementary surface.
fn distance_to(surface: &dyn ParametricSurface, point: Point, tol: Tolerance) -> f64 {
    let signed = match surface.as_elementary() {
        Some(ElementarySurface::Plane(plane)) => plane.signed_distance(point),
        Some(ElementarySurface::Cylinder(cylinder)) => {
            BandSurface::signed_distance(&cylinder, point)
        }
        Some(ElementarySurface::Cone(cone)) => BandSurface::signed_distance(&cone, point),
        Some(ElementarySurface::Sphere(sphere)) => BandSurface::signed_distance(&sphere, point),
        Some(ElementarySurface::Torus(torus)) => BandSurface::signed_distance(&torus, point),
        None => surface.project_point(point, tol).point.distance(point),
    };
    signed.abs()
}

/// The farthest a hit may stand past a face's border, in confusions, for
/// the curve to be read against that border.
const MOST_BESIDE: f64 = 1e5;

/// How far past the border of the face `side` the curve may cross its
/// carrier and still pass within confusion of the border, when `hit`, `past`
/// the face's ranges, stands no farther: twice the confusion over the sine
/// of the angle between the curve and the surface, once for the curve and
/// once for the border.
pub(super) fn reach_beside(
    (hit, past): (&CurveSurfaceHit, f64),
    curve: &impl ParametricCurve,
    side: &Restriction<'_>,
    tol: Tolerance,
) -> Option<f64> {
    if past > MOST_BESIDE * tol.confusion {
        return None;
    }
    let (u, v) = hit.surface_parameters;
    let along = curve.derivative(hit.curve_parameter, 1);
    let sine = side
        .basis
        .normal(u, v, tol)
        .map_or(0.0, |normal| along.dot(normal).abs() / along.magnitude());
    let reach = (2.0 / sine).min(MOST_BESIDE) * tol.confusion;
    (past <= reach).then_some(reach)
}

/// Adds to `hits` the contact of `curve` with the border of the face
/// `side` that `beside`, a hit past the border, stands for: an edge ending
/// on a face's edge meets it there though it crosses the carrier beyond
/// (#599). It is where the curve and the border meet as two curves do, the
/// nearest to `beside`, unless a hit is there already.
#[cold]
#[inline(never)]
pub(super) fn add_border_contact<C: CurveOperand>(
    hits: &mut CurveSurfaceHitList,
    (beside, reach): (CurveSurfaceHit, f64),
    curve: &C,
    side: &Restriction<'_>,
    tol: Tolerance,
) {
    let whole = curve.untrimmed_curve();
    let piece = curve
        .basis_and_range()
        .1
        .and_then(|(first, last)| TrimmedCurve::new(whole.clone(), first, last).ok());
    let mut nearest: Option<CurveSurfaceHit> = None;
    for (border, _) in side.borders() {
        let Some(border_curve) = border.curve(side.basis, tol) else {
            continue;
        };
        let found = match &piece {
            Some(piece) => piece.intersect(&border_curve, tol),
            None => whole.intersect(&border_curve, tol),
        };
        let met = found
            .hits()
            .iter()
            .map(|hit| (hit.first_parameter, hit.point, hit.second_parameter));
        let along = found.overlaps().iter().map(|overlap| {
            let (start, end) = overlap.first_range;
            let t = beside.curve_parameter.clamp(start, end);
            let point = whole.point_at(t);
            (t, point, border_curve.project_point(point, tol).parameter)
        });
        for (curve_parameter, point, on_border) in met.chain(along) {
            let away = point.distance(beside.point);
            if away <= 2.0 * reach
                && nearest.is_none_or(|kept| away < kept.point.distance(beside.point))
            {
                nearest = Some(CurveSurfaceHit {
                    curve_parameter,
                    surface_parameters: border.at(on_border),
                    point,
                    multiplicity: beside.multiplicity,
                });
            }
        }
    }
    if let Some(contact) = nearest
        && hits
            .iter()
            .all(|hit| hit.point.distance(contact.point) > tol.confusion)
    {
        hits.push(contact);
        hits.sort_by(|a, b| a.curve_parameter.total_cmp(&b.curve_parameter));
    }
}

/// The curve of `found` over its range, `None` when that is unbounded.
fn piece_of(found: &IntersectionCurve) -> Option<TrimmedCurve> {
    let (start, end) = found.parameter_range;
    TrimmedCurve::new(found.curve.clone(), start, end).ok()
}

/// The stretches of `curve` within confusion of `surface`: exact on an
/// elementary surface, on another the whole curve or nothing, by samples.
fn stretches_on(
    curve: &TrimmedCurve,
    surface: &dyn ParametricSurface,
    tol: Tolerance,
) -> Vec<(f64, f64)> {
    if let Some(elementary) = surface.as_elementary() {
        let found = curve.intersect(&Surface::from(elementary), tol);
        return found.overlaps().iter().map(|o| o.curve_range).collect();
    }
    let range = curve.bounds();
    let on_surface = (0..FREEFORM_SAMPLES).all(|k| {
        let t = along(range, k as f64 / (FREEFORM_SAMPLES - 1) as f64);
        distance_to(surface, curve.point_at(t), tol) <= tol.confusion
    });
    if on_surface { vec![range] } else { Vec::new() }
}

/// Whether `curve` runs along `found`, one contact with it: the surfaces
/// stay within confusion of each other from each of its points to the
/// nearest of `found`, read halfway between the two.
fn runs_along(
    curve: &TrimmedCurve,
    found: &IntersectionCurve,
    bases: [&dyn ParametricSurface; 2],
    tol: Tolerance,
) -> bool {
    let Some(found) = piece_of(found) else {
        return false;
    };
    SAMPLES.into_iter().all(|fraction| {
        let point = curve.point_at(along(curve.bounds(), fraction));
        let nearest = found.project_point(point, tol).point;
        let halfway = point + (nearest - point) * 0.5;
        point.distance(nearest) <= tol.confusion
            || bases
                .iter()
                .all(|basis| distance_to(*basis, halfway, tol) <= tol.confusion)
    })
}
