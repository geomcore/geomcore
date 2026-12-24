//! The borders of trimmed surfaces that lie on the other surface (#598,
//! ADR 0039): two faces joined along an edge touch there, wherever their
//! carriers cross.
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
use crate::geometry::surfaces::{ParametricSurface, Restriction, Surface};
use crate::operations::intersect::results::IntersectionCurve;
use crate::operations::intersect::routing::Intersect;
use crate::{BoundingBox, Point, Tolerance};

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
        for border in side.sides() {
            let seam = if border.along_u {
                (side.basis.v_period(), side.v_range)
            } else {
                (side.basis.u_period(), side.u_range)
            };
            if seam.0.is_some_and(|period| seam.1.1 - seam.1.0 >= period) {
                continue;
            }
            let (first, last) = border.running;
            let near = [first, last, 0.5 * (first + last)].into_iter().all(|s| {
                let (u, v) = border.at(s);
                away(other, side.basis.point_at(u, v), tol) <= NEAR * tol.confusion
            });
            if !near {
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
        .map(|t| away(other, curve.point_at(t), tol))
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
/// confusion.
fn away(surface: &dyn ParametricSurface, point: Point, tol: Tolerance) -> f64 {
    surface.project_point(point, tol).point.distance(point)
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
        away(surface, curve.point_at(t), tol) <= tol.confusion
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
                .all(|basis| away(*basis, halfway, tol) <= tol.confusion)
    })
}
