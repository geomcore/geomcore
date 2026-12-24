use std::f64::consts::{FRAC_PI_2, TAU};

use super::*;
use crate::prelude::*;
use crate::{
    Axis, BSplineCurve, BSplineSurface, Circle, Cone, Cylinder, ElementarySurface, Ellipse,
    ExtrusionSurface, Frame, Line, Line2D, Plane, Point2D, RevolutionSurface, Sphere, Torus,
    TrimmedCurve2D, Vector2D, curve_3d_to_uv_within, uv_curve_to_3d_within,
};

const TOL: Tolerance = Tolerance::DEFAULT;

fn tilted() -> Frame {
    Frame::new(
        Point::new(1.0, -2.0, 0.5),
        Vector::new(0.3, -0.4, 1.0),
        Vector::new(1.0, 0.2, 0.0),
    )
    .unwrap()
}

/// A rational bicubic over `[0, 2] × [0, 1]` with an interior knot, wavy
/// enough that its normal turns.
fn bspline() -> BSplineSurface {
    let poles: Vec<Vec<Point>> = (0..5)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let (x, y) = (i as f64, j as f64);
                    Point::new(x, y, 0.4 * (0.7 * x).sin() * (0.4 * y + 0.3).cos())
                })
                .collect()
        })
        .collect();
    let weights: Vec<Vec<f64>> = (0..5)
        .map(|i| {
            (0..4)
                .map(|j| 1.0 + 0.3 * ((i * 3 + j) % 4) as f64)
                .collect()
        })
        .collect();
    BSplineSurface::new_rational(
        3,
        3,
        poles,
        weights,
        vec![0.0, 1.0, 2.0],
        vec![4, 1, 4],
        vec![0.0, 1.0],
        vec![4, 4],
        false,
        false,
    )
    .unwrap()
}

/// The bases the tests offset: a B-spline, the extrusion of an ellipse
/// and the revolution of a B-spline profile.
fn bases() -> Vec<Surface> {
    let ellipse = Ellipse::from_frame(tilted(), 3.0, 2.0).unwrap();
    let profile = BSplineCurve::new(
        3,
        vec![
            Point::new(2.0, 0.0, -1.0),
            Point::new(3.0, 0.0, 0.0),
            Point::new(2.5, 0.0, 1.0),
            Point::new(3.5, 0.0, 2.0),
        ],
        vec![0.0, 1.0],
        vec![4, 4],
        false,
    )
    .unwrap();
    let axis = Axis::new(Point::ORIGIN, Vector::Z).unwrap();
    vec![
        bspline().into(),
        ExtrusionSurface::new(ellipse.into(), Vector::new(0.2, 0.1, 1.0))
            .unwrap()
            .into(),
        RevolutionSurface::new(profile.into(), axis).unwrap().into(),
    ]
}

/// Parameter pairs inside the bounds, away from their ends.
fn parameters(surface: &impl ParametricSurface) -> Vec<(f64, f64)> {
    let inside = |(first, last): (f64, f64)| {
        if first.is_finite() && last.is_finite() {
            [0.15, 0.4, 0.73].map(|share| first + share * (last - first))
        } else {
            [-1.2, 0.3, 1.7]
        }
    };
    let (us, vs) = (inside(surface.u_bounds()), inside(surface.v_bounds()));
    us.iter()
        .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
        .collect()
}

fn assert_close(got: Vector, expected: Vector, scale: f64, what: &str) {
    assert!(
        (got - expected).magnitude() <= scale * (1.0 + expected.magnitude()),
        "{what}: {got:?} != {expected:?}"
    );
}

#[test]
fn test_points_are_the_basis_points_moved_along_the_normal() {
    for basis in bases() {
        for distance in [0.4, -0.3] {
            let offset = OffsetSurface::new(basis.clone(), distance).unwrap();
            for (u, v) in parameters(&basis) {
                let normal = basis.normal(u, v, TOL).unwrap();
                let expected = basis.point_at(u, v) + distance * normal;
                assert!(
                    offset.point_at(u, v).distance(expected) < 1e-12,
                    "{basis:?}"
                );
            }
        }
    }
}

/// The offset of an elementary basis, evaluated through the normal's
/// derivatives, against the elementary offset in closed form: the point
/// and every derivative up to the second order.
#[test]
fn test_derivatives_match_the_elementary_offsets() {
    let frame = tilted();
    let elementary: [ElementarySurface; 5] = [
        Plane::from_frame(frame).into(),
        Cylinder::from_frame(frame, 2.0).unwrap().into(),
        Cone::from_frame(frame, 0.4, 2.0).unwrap().into(),
        Sphere::from_frame(frame, 2.0).unwrap().into(),
        Torus::from_frame(frame, 5.0, 1.5).unwrap().into(),
    ];
    for surface in elementary {
        for surface in [surface, surface.reversed_u()] {
            for distance in [0.6, -0.5] {
                let general = OffsetSurface::new(surface, distance).unwrap();
                let exact = surface.offset(distance, TOL).unwrap();
                for (u, v) in [(0.4, 0.3), (2.0, -0.8), (4.5, 1.2)] {
                    let (point, first, second) = general.second_derivatives(u, v);
                    let (exact_point, exact_first, exact_second) = exact.second_derivatives(u, v);
                    assert!(point.distance(exact_point) < 1e-12, "{surface:?}");
                    for (got, expected) in first.iter().zip(exact_first) {
                        assert_close(*got, expected, 1e-12, "first derivative");
                    }
                    for (got, expected) in second.iter().zip(exact_second) {
                        assert_close(*got, expected, 1e-11, "second derivative");
                    }
                }
            }
        }
    }
}

/// On the bases with no elementary offset, the first derivatives against
/// central differences of the points, and the second against those of
/// the first: the latter checks the bases' third derivatives too.
#[test]
fn test_derivatives_match_differences() {
    let h = 1e-6;
    for basis in bases() {
        let offset = OffsetSurface::new(basis.clone(), 0.35).unwrap();
        for (u, v) in parameters(&basis) {
            let (_, [su, sv], [suu, suv, svv]) = offset.second_derivatives(u, v);
            let point = |u: f64, v: f64| offset.point_at(u, v);
            let first = |u: f64, v: f64| offset.first_derivatives(u, v).1;
            assert_close(
                su,
                (point(u + h, v) - point(u - h, v)) * (0.5 / h),
                1e-6,
                "Su",
            );
            assert_close(
                sv,
                (point(u, v + h) - point(u, v - h)) * (0.5 / h),
                1e-6,
                "Sv",
            );
            let (along_u, along_v) = (
                [first(u + h, v), first(u - h, v)],
                [first(u, v + h), first(u, v - h)],
            );
            let difference =
                |pair: [[Vector; 2]; 2], k: usize| (pair[0][k] - pair[1][k]) * (0.5 / h);
            assert_close(suu, difference(along_u, 0), 1e-5, "Suu");
            assert_close(suv, difference(along_v, 0), 1e-5, "Suv");
            assert_close(suv, difference(along_u, 1), 1e-5, "Svu");
            assert_close(svv, difference(along_v, 1), 1e-5, "Svv");
            assert_eq!(offset.derivative(u, v, 1, 1), suv);
            assert_eq!(offset.derivative(u, v, 0, 1), sv);
        }
    }
}

#[test]
fn test_an_offset_of_an_offset_adds_the_distances() {
    let basis = bspline();
    let once = OffsetSurface::new(basis.clone(), 0.5).unwrap();
    let twice = OffsetSurface::new(once.clone(), -0.2).unwrap();
    assert_eq!(twice.basis(), &Surface::from(basis.clone()));
    assert_eq!(twice.distance(), 0.5 - 0.2);
    assert_eq!(
        OffsetSurface::new(once, f64::INFINITY),
        Err(OffsetSurfaceConstructionError::NonFinite)
    );
    assert_eq!(
        OffsetSurface::new(basis, f64::NAN),
        Err(OffsetSurfaceConstructionError::NonFinite)
    );
}

#[test]
fn test_domain_comes_from_the_basis() {
    for basis in bases() {
        let offset = OffsetSurface::new(basis.clone(), 0.3).unwrap();
        assert_eq!(offset.u_bounds(), basis.u_bounds());
        assert_eq!(offset.v_bounds(), basis.v_bounds());
        assert_eq!(offset.u_period(), basis.u_period());
        assert_eq!(offset.v_period(), basis.v_period());
        assert_eq!(offset.is_u_closed(TOL), basis.is_u_closed(TOL));
        assert_eq!(offset.is_v_closed(TOL), basis.is_v_closed(TOL));
    }
    // A cubic with a simple interior knot is C² there: the offset C¹.
    let offset = OffsetSurface::new(bspline(), 0.3).unwrap();
    assert_eq!(offset.continuity_u(1.0, TOL), Continuity::Order(1));
    assert_eq!(offset.min_continuity_u(), Continuity::Order(1));
    assert_eq!(offset.min_continuity_v(), Continuity::Smooth);
}

#[test]
fn test_reversal_and_mirror_keep_the_points() {
    let mirror = Transform::mirror_plane(tilted());
    let scaling = Transform::scaling(Point::new(0.5, 0.0, 1.0), 2.5);
    for basis in bases() {
        let offset = OffsetSurface::new(basis, 0.4).unwrap();
        let (reversed_u, reversed_v) = (offset.reversed_u(), offset.reversed_v());
        let mirrored = offset.transformed(mirror).unwrap();
        let scaled = offset.transformed(scaling).unwrap();
        assert_eq!(mirrored.distance(), -0.4);
        assert_eq!(scaled.distance(), 1.0);
        for (u, v) in parameters(&offset) {
            let point = offset.point_at(u, v);
            let on_reversed = reversed_u.point_at(offset.u_reversed_parameter(u), v);
            assert!(on_reversed.distance(point) < 1e-12);
            let on_reversed = reversed_v.point_at(u, offset.v_reversed_parameter(v));
            assert!(on_reversed.distance(point) < 1e-12);
            let image = mirrored.point_at(u, v);
            assert!(image.distance(mirror.apply_point(point)) < 1e-12);
        }
    }
}

#[test]
fn test_projection_maps_the_basis_projection() {
    for basis in bases() {
        let offset = OffsetSurface::new(basis.clone(), 0.3).unwrap();
        for (u, v) in parameters(&basis) {
            let normal = basis.normal(u, v, TOL).unwrap();
            for height in [0.0, 0.2, -0.5] {
                let point = offset.point_at(u, v) + height * normal;
                let projection = offset.project_point(point, TOL);
                assert!(
                    (projection.u - u).abs() < 1e-7 && (projection.v - v).abs() < 1e-7,
                    "{basis:?} at ({u}, {v}): {projection:?}"
                );
                assert!((projection.distance - height.abs()).abs() < 1e-9);
                assert!(projection.point.distance(offset.point_at(u, v)) < 1e-9);
            }
            assert!(offset.contains(offset.point_at(u, v), TOL));
        }
    }
}

/// An offset toward the centre of a sphere past its radius folds
/// everywhere: the projection is undefined rather than the far side.
#[test]
fn test_projection_past_a_fold_is_undefined() {
    let sphere = Sphere::from_frame(tilted(), 1.0).unwrap();
    let folded = OffsetSurface::new(sphere, -1.5).unwrap();
    let projection = folded.project_point(Point::new(3.0, 1.0, 0.0), TOL);
    assert!(projection.u.is_nan() && projection.distance.is_nan());
    assert!(!folded.contains(folded.point_at(0.3, 0.2), TOL));
    // Short of the centre it does not fold.
    let unfolded = OffsetSurface::new(sphere, -0.5).unwrap();
    let point = unfolded.point_at(0.3, 0.2);
    assert!(unfolded.contains(point, TOL));
}

/// An extrusion of an ellipse of semi-axes 2 and 0.5 offset inward by 0.3
/// folds near the ends of the major axis, where the radius of curvature is
/// 0.125, and not near those of the minor axis, where it is 8. A point of
/// the offset projects onto itself where the offset does not fold there,
/// and is undefined where it does: never onto another point, though the
/// basis's closest point to one on the swallowtail is elsewhere.
#[test]
fn test_projection_is_the_closest_point_or_undefined_on_a_partial_fold() {
    let ellipse = Ellipse::new(Point::ORIGIN, Vector::Z, Vector::X, 2.0, 0.5).unwrap();
    let extrusion = ExtrusionSurface::new(ellipse.into(), Vector::Z).unwrap();
    // The ellipse turns counterclockwise about +z, so the normal points out.
    let offset = OffsetSurface::new(extrusion, -0.3).unwrap();
    let (mut folded, mut projected) = (0, 0);
    for i in 0..64 {
        let u = TAU * f64::from(i) / 64.0;
        let point = offset.point_at(u, 0.7);
        let projection = offset.project_point(point, TOL);
        if projection.distance.is_nan() {
            folded += 1;
            assert!(projection.u.is_nan() && projection.point.x.is_nan());
            continue;
        }
        projected += 1;
        assert!(
            projection.distance <= 1e-9,
            "u {u}: {}",
            projection.distance
        );
        assert!(projection.point.distance(point) <= 1e-9);
    }
    assert!(
        folded > 0 && projected > 32,
        "{folded} folded, {projected} projected"
    );
    // A point beyond the offset, outside the ellipse, is certified by the
    // basis's projection alone.
    let outside = Point::new(0.0, 1.5, 0.2);
    let projection = offset.project_point(outside, TOL);
    assert!((projection.distance - (1.5 - 0.2)).abs() <= 1e-9);
}

#[test]
fn test_box_holds_the_offset() {
    let offset = OffsetSurface::new(bspline(), -0.7).unwrap();
    let boxes = [
        offset.bounding_box().unwrap(),
        offset.tight_bounding_box(TOL).unwrap(),
    ];
    for k in 0..=20 {
        for l in 0..=20 {
            let point = offset.point_at(0.1 * k as f64, 0.05 * l as f64);
            assert!(boxes.iter().all(|b| b.encloses(point)), "{point:?}");
        }
    }
    let extrusion = &bases()[1];
    let unbounded = OffsetSurface::new(extrusion.clone(), 0.2).unwrap();
    assert_eq!(unbounded.bounding_box(), None);
}

/// At a sphere's pole the offset is the pole moved along the axis; at
/// the apex of a cone's B-spline patch it is the circle the meridians'
/// normals sweep, continuous with the points beside it.
#[test]
fn test_singular_points_take_the_limit_of_the_normal() {
    let sphere = Sphere::from_frame(tilted(), 2.0).unwrap();
    let general = OffsetSurface::new(sphere, 0.5).unwrap();
    let exact = sphere.offset(0.5, TOL).unwrap();
    for u in [0.0, 1.0, 4.0] {
        let pole = general.point_at(u, FRAC_PI_2);
        assert!(pole.distance(exact.point_at(u, FRAC_PI_2)) < 1e-12);
        let (_, [su, sv]) = general.first_derivatives(u, FRAC_PI_2);
        assert!(su.is_finite() && sv.is_finite());
    }
    let cone = Cone::from_frame(Frame::WORLD, 0.4, 0.0).unwrap();
    let patch = cone.to_bspline_patch((0.0, TAU), (0.0, 2.0)).unwrap();
    let offset = OffsetSurface::new(patch.clone(), 0.3).unwrap();
    let (v_first, _) = patch.v_bounds();
    for u in [0.3, 1.7, 3.0] {
        let at_apex = offset.point_at(u, v_first);
        let beside = offset.point_at(u, v_first + 1e-9);
        assert!(at_apex.is_finite());
        assert!(at_apex.distance(beside) < 1e-6, "{at_apex:?} {beside:?}");
        let (_, first, second) = offset.second_derivatives(u, v_first);
        assert!(first.iter().chain(&second).all(|d| d.is_finite()));
    }
}

#[test]
fn test_iso_curves_are_not_analytic() {
    let offset = OffsetSurface::new(bspline(), 0.3).unwrap();
    assert_eq!(offset.u_iso(0.5), Err(SurfaceIsoError::NotAnalytic));
    assert_eq!(offset.v_iso(f64::NAN), Err(SurfaceIsoError::NonFinite));
    assert_eq!(
        Surface::from(offset.clone()).u_iso(0.5),
        Err(SurfaceIsoError::NotAnalytic)
    );
}

/// A UV line mapped to 3D on the offset within a deviation and back
/// gives the line again: the inversion runs through the basis's
/// projection, in the basis's parameters.
#[test]
fn test_curves_map_to_and_from_uv_within_a_deviation() {
    let offset = OffsetSurface::new(bspline(), 0.25).unwrap();
    let line = Line2D::new(Point2D::new(0.2, 0.1), Vector2D::new(1.5, 0.7)).unwrap();
    let uv_curve = TrimmedCurve2D::new(line, 0.0, 1.0).unwrap();
    let in_space = uv_curve_to_3d_within(&offset, &uv_curve, 1e-6, TOL).unwrap();
    let back = curve_3d_to_uv_within(&offset, in_space.curve(), 1e-6, TOL).unwrap();
    for t in [0.0, 0.3, 0.77, 1.0] {
        let expected = uv_curve.point_at(t);
        let on_back = offset.point_at(back.curve().point_at(t).x, back.curve().point_at(t).y);
        assert!(
            on_back.distance(offset.point_at(expected.x, expected.y)) < 1e-5,
            "at {t}"
        );
    }
}

/// An offset surface meets a plane by the numeric search: the curves lie
/// on both.
#[test]
fn test_intersection_with_a_plane_is_numeric_and_lies_on_both() {
    let offset = OffsetSurface::new(bspline(), 0.3).unwrap();
    let plane = Plane::new(Point::new(1.0, 0.0, 0.0), Vector::new(1.0, 0.1, 0.0)).unwrap();
    let result = offset.intersect(&plane, TOL);
    assert_eq!(result.method(), crate::IntersectionMethod::Numeric);
    assert!(!result.curves().is_empty());
    for curve in result.curves() {
        let (first, last) = curve.parameter_range;
        for k in 0..=8 {
            let t = first + (last - first) * (k as f64 / 8.0);
            let point = curve.curve.point_at(t);
            assert!(plane.contains(point, TOL), "{point:?}");
            let on_offset = offset.project_point(point, TOL);
            assert!(on_offset.distance < 1e-5, "{on_offset:?}");
        }
    }
    let line = Line::new(Point::new(1.0, 0.5, -3.0), Vector::Z).unwrap();
    let hits = line.intersect(&offset, TOL);
    assert_eq!(hits.hits().len(), 1);
}

#[test]
fn test_projection_beside_the_seam_stays_in_the_period() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let extrusion = ExtrusionSurface::new(circle.into(), Vector::Z).unwrap();
    let offset = OffsetSurface::new(extrusion, 0.3).unwrap();
    for angle in [-1e-9_f64, -1e-12, -1e-15, -1e-17, 0.0, 1e-17, 1e-12] {
        let point = Point::new(3.0 * angle.cos(), 3.0 * angle.sin(), 0.4);
        let u = offset.project_point(point, TOL).u;
        assert!((0.0..TAU).contains(&u), "{angle:e}: {u}");
    }
}
