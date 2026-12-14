//! A plane and a cone, either trimmed, judged over their patches: a plane
//! within confusion of the apex is tangent along the nearest generator
//! when that generator stays within confusion of it as far from the apex
//! as the patches reach (ADR 0062).

use crate::Tolerance;
use crate::geometry::surfaces::{Cone, ElementarySurface, ParametricSurface, Plane, Restriction};
use crate::operations::intersect::exact::surface_surface::{
    cone_reference_reach, plane_cone_within,
};
use crate::operations::intersect::results::SurfaceSurfaceIntersection;
use crate::operations::intersect::routing::closed_form::SurfaceKind;

/// The section of a plane and a cone, in either order, each restricted to
/// its side when trimmed, judged over the patches' reach; `None` for any
/// other pair. Always inlined: for concrete operands the match on the
/// kinds folds away, and every other pair pays nothing.
#[inline(always)]
pub(super) fn plane_cone_over_patches(
    (first, first_side): (SurfaceKind<'_>, Option<Restriction<'_>>),
    (second, second_side): (SurfaceKind<'_>, Option<Restriction<'_>>),
    tol: Tolerance,
) -> Option<SurfaceSurfaceIntersection> {
    use ElementarySurface::{Cone as ConeKind, Plane as PlaneKind};
    use SurfaceKind::Elementary;
    match (&first, &second) {
        (Elementary(PlaneKind(plane)), Elementary(ConeKind(cone))) => {
            plane_cone_section(plane, first_side, cone, second_side, tol)
        }
        (Elementary(ConeKind(cone)), Elementary(PlaneKind(plane))) => {
            plane_cone_section(plane, second_side, cone, first_side, tol)
        }
        _ => None,
    }
}

/// The section of `plane` and `cone`, each restricted to its side when
/// trimmed, judged over the patches' reach.
fn plane_cone_section(
    plane: &Plane,
    plane_side: Option<Restriction<'_>>,
    cone: &Cone,
    cone_side: Option<Restriction<'_>>,
    tol: Tolerance,
) -> Option<SurfaceSurfaceIntersection> {
    let reach = || patches_reach(plane, plane_side, cone, cone_side, tol);
    plane_cone_within(plane, cone, reach, tol).into_family(tol)
}

/// How far from the cone's apex a point on both patches can lie: the
/// nearer of the cone patch's farthest point along its generators and the
/// plane patch's farthest corner. The cone's reference reach when neither
/// side bounds it.
fn patches_reach(
    plane: &Plane,
    plane_side: Option<Restriction<'_>>,
    cone: &Cone,
    cone_side: Option<Restriction<'_>>,
    tol: Tolerance,
) -> f64 {
    let apex = cone.apex();
    // `v` runs along the generators at unit speed, from the reference
    // circle; the apex is where the radius vanishes.
    let along_generators = cone_side.map(|side| {
        let apex_v = -cone.reference_radius() / cone.half_angle().sin();
        let (start, end) = side.v_range;
        (start - apex_v).abs().max((end - apex_v).abs())
    });
    // The patch is a rectangle of the plane, so its farthest point from
    // the apex is a corner.
    let across_plane = plane_side.map(|side| {
        let ((u0, u1), (v0, v1)) = (side.u_range, side.v_range);
        [(u0, v0), (u0, v1), (u1, v0), (u1, v1)]
            .into_iter()
            .map(|(u, v)| apex.distance(plane.point_at(u, v)))
            .fold(0.0, f64::max)
    });
    let reach = match (along_generators, across_plane) {
        (Some(cone), Some(plane)) => cone.min(plane),
        (one, other) => one.or(other).unwrap_or(f64::INFINITY),
    };
    if reach.is_finite() {
        reach
    } else {
        cone_reference_reach(cone, tol)
    }
}
