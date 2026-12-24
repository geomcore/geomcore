use super::{Curve3DToUvError, PI, TAU};
use crate::base::transform::Transformable;
use crate::geometry::curves::{Curve2D, ParametricCurve, ParametricCurve2D};
use crate::geometry::surfaces::ParametricSurface;
use crate::math::elementary::curve::in_period;
use crate::{
    BSplineCurve, BezierCurve, Circle, Cylinder, Ellipse, Frame, Hyperbola, Line, Parabola, Plane,
    Point, Point2D, Sphere, Tolerance, TrimmedCurve, Vector, Vector2D,
};

#[test]
fn test_circle_on_cylinder_radius_mismatch_is_not_on_surface() {
    // A radius-1 circle cannot lie on a radius-2 cylinder even though its
    // axis is coaxial: the projection would be geometrically consistent
    // (normal parallel to axis) but off-surface.
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let circle = Circle::new(Point::new(0.0, 0.0, 1.0), Vector::Z, 1.0).unwrap();
    assert_eq!(
        cylinder.curve_3d_to_uv(&circle.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
}

#[test]
fn test_curve_3d_to_uv_follows_the_confusion_tolerance() {
    // A radius off by 1e-4 lies on the cylinder at confusion 1e-3, and
    // one off by 1e-6 does not at the default 1e-7 (#26).
    let loose = Tolerance {
        confusion: 1e-3,
        ..Tolerance::DEFAULT
    };
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let center = Point::new(0.0, 0.0, 2.0);
    let wide = Circle::new(center, Vector::Z, 1.0 + 1e-4).unwrap();
    assert!(matches!(
        cylinder.curve_3d_to_uv(&wide.into(), loose),
        Ok(Curve2D::Line(_))
    ));
    assert_eq!(
        cylinder.curve_3d_to_uv(&wide.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
    let slightly_wide = Circle::new(center, Vector::Z, 1.0 + 1e-6).unwrap();
    assert_eq!(
        cylinder.curve_3d_to_uv(&slightly_wide.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
    // A line 1e-4 off a plane.
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let line = Line::new(Point::new(0.0, 0.0, 1e-4), Vector::X).unwrap();
    assert!(matches!(
        plane.curve_3d_to_uv(&line.into(), loose),
        Ok(Curve2D::Line(_))
    ));
    assert_eq!(
        plane.curve_3d_to_uv(&line.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
}

#[test]
fn test_great_circle_near_a_meridian_follows_the_confusion_tolerance() {
    // Tilted 1e-5 rad from a meridian, a radius-10 great circle strays
    // 1e-4 from it: a meridian at confusion 1e-3, not at the default.
    let loose = Tolerance {
        confusion: 1e-3,
        ..Tolerance::DEFAULT
    };
    let sphere = Sphere::new(Point::ORIGIN, 10.0).unwrap();
    let normal = Vector::new(1.0, 0.0, 1e-5);
    let circle = Circle::new(Point::ORIGIN, normal, 10.0).unwrap();
    assert_eq!(
        sphere.curve_3d_to_uv(&circle.into(), loose),
        Err(Curve3DToUvError::ThroughPole)
    );
    assert_eq!(
        sphere.curve_3d_to_uv(&circle.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
    // Tilted 1e-3 rad it strays 1e-2: a great circle, not a meridian.
    let steep = Circle::new(Point::ORIGIN, Vector::new(1.0, 0.0, 1e-3), 10.0).unwrap();
    assert_eq!(
        sphere.curve_3d_to_uv(&steep.into(), loose),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_line_skew_to_cylinder_axis_is_not_analytic() {
    // A line not parallel to the axis has no straight-line 2D image: the
    // geometric failure condition fires first, before any on-surface test.
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let line = Line::new(Point::new(2.0, 0.0, 0.0), Vector::new(1.0, 0.0, 1.0)).unwrap();
    assert_eq!(
        cylinder.curve_3d_to_uv(&line.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_line_on_plane_perpendicular_is_not_on_surface() {
    // A line pointing out of the plane projects to a zero-length 2D
    // direction, which is reported as off-surface rather than a garbage
    // parametrization.
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let line = Line::new(Point::ORIGIN, Vector::Z).unwrap();
    assert_eq!(
        plane.curve_3d_to_uv(&line.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
}

#[test]
fn test_curve_3d_to_uv_error_display_and_is_std_error() {
    fn takes_error(_e: &dyn std::error::Error) {}
    takes_error(&Curve3DToUvError::NotAnalytic);
    assert!(!Curve3DToUvError::NotAnalytic.to_string().is_empty());
    assert!(!Curve3DToUvError::CurveNotOnSurface.to_string().is_empty());
}

// ---- sphere meridians (#313) ----

/// A meridian of `sphere` in the plane through its axis at angle `phi`,
/// starting at the north pole.
fn meridian_from_the_north_pole(sphere: &Sphere, phi: f64) -> Circle {
    let normal = Vector::new(-phi.sin(), phi.cos(), 0.0);
    let frame = Frame::new(sphere.frame().origin(), normal, Vector::Z).unwrap();
    Circle::from_frame(frame, sphere.radius()).unwrap()
}

#[test]
fn test_a_whole_meridian_runs_through_the_poles_and_is_refused() {
    // A line in (u, v) would leave the v bounds past each pole, where the
    // meridian's u jumps by pi.
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    for phi in [0.0, 1.0, PI, 5.0] {
        let circle = meridian_from_the_north_pole(&sphere, phi);
        assert_eq!(
            sphere.curve_3d_to_uv(&circle.into(), Tolerance::DEFAULT),
            Err(Curve3DToUvError::ThroughPole)
        );
    }
    // A meridian's circle of another radius is off the sphere.
    let smaller = Circle::new(Point::ORIGIN, Vector::Y, 1.5).unwrap();
    assert_eq!(
        sphere.curve_3d_to_uv(&smaller.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
    assert!(
        Curve3DToUvError::ThroughPole
            .to_string()
            .contains("curve_3d_to_uv_within")
    );
}

#[test]
fn test_a_meridian_arc_from_pole_to_pole_is_a_line_within_the_v_bounds() {
    let sphere = Sphere::new(Point::new(1.0, -2.0, 0.5), 2.0).unwrap();
    for phi in [0.0, 1.0, PI, 5.0] {
        let circle = meridian_from_the_north_pole(&sphere, phi);
        // The two halves of the meridian, each from pole to pole, and a
        // piece inside each.
        for (start, end) in [(0.0, PI), (PI, TAU), (0.3, 2.0), (4.0, 5.5)] {
            let arc = TrimmedCurve::new(circle.into(), start, end).unwrap();
            let uv = sphere
                .trimmed_curve_3d_to_uv(&arc, Tolerance::DEFAULT)
                .unwrap();
            let (low, high) = sphere.v_bounds();
            for k in 0..=8 {
                let t = start + (end - start) * f64::from(k) / 8.0;
                let at = uv.point_at(t);
                assert!(
                    at.y >= low - 1e-12 && at.y <= high + 1e-12,
                    "phi {phi}, t {t}: v {}",
                    at.y
                );
                assert!((0.0..TAU).contains(&at.x), "phi {phi}: u {}", at.x);
                let on_sphere = sphere.point_at(at.x, at.y);
                assert!(
                    on_sphere.distance(circle.point_at(t)) < 1e-12,
                    "phi {phi}, t {t}"
                );
            }
        }
    }
}

#[test]
fn test_a_meridian_arc_across_a_pole_is_refused() {
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    let circle = meridian_from_the_north_pole(&sphere, 0.7);
    for (start, end) in [(-0.5, 0.5), (3.0, 3.3), (0.0, 4.0)] {
        let arc = TrimmedCurve::new(circle.into(), start, end).unwrap();
        assert_eq!(
            sphere.trimmed_curve_3d_to_uv(&arc, Tolerance::DEFAULT),
            Err(Curve3DToUvError::ThroughPole),
            "({start}, {end})"
        );
    }
}

// ---- ellipse, parabola, hyperbola and B-spline on a plane (#95) ----

/// A plane tilted off the axes, and a frame lying in it.
fn tilted_plane() -> (Plane, Frame) {
    let normal = Vector::new(1.0, 2.0, 2.0);
    let frame = Frame::new(
        Point::new(1.0, -2.0, 0.5),
        normal,
        Vector::new(2.0, 1.0, -2.0),
    )
    .unwrap();
    (Plane::from_frame(frame), frame)
}

/// `surface(uv_curve(t)) == curve(t)` at a few parameters.
fn assert_consistent(
    uv_curve: &Curve2D,
    plane: &Plane,
    curve: impl Fn(f64) -> Point,
    params: &[f64],
) {
    for &t in params {
        let uv = uv_curve.point_at(t);
        let on_surface = plane.point_at(uv.x, uv.y);
        assert!(
            on_surface.distance(curve(t)) < 1e-9,
            "t={t}: {on_surface:?} != {:?}",
            curve(t)
        );
    }
}

#[test]
fn test_ellipse_on_tilted_plane_maps_to_ellipse2d() {
    let (plane, frame) = tilted_plane();
    // Offset center, rotated major axis, both inside the plane.
    let center = frame.origin() + 0.7 * frame.x_direction() - 1.1 * frame.y_direction();
    let x_hint = 0.6 * frame.x_direction() + 0.8 * frame.y_direction();
    let ellipse = Ellipse::new(center, frame.z_direction(), x_hint, 3.0, 1.5).unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&ellipse.into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Ellipse(image) = uv_curve else {
        panic!("expected an Ellipse2D, got {uv_curve:?}");
    };
    assert_close(image.major_radius(), 3.0);
    assert_close(image.minor_radius(), 1.5);
    assert_close(image.center().x, 0.7);
    assert_close(image.center().y, -1.1);
    assert_close(image.frame().x_direction().x, 0.6);
    assert_close(image.frame().x_direction().y, 0.8);
    assert_consistent(
        &uv_curve,
        &plane,
        |t| ellipse.point_at(t),
        &[0.0, 1.0, 2.5, 5.0],
    );
}

#[test]
fn test_conics_on_plane_follow_an_indirect_frame() {
    // Mirrored curve frame: the 3D curve runs the other way around its
    // normal, and so must the 2D curve.
    let (plane, frame) = tilted_plane();
    let mirrored = Frame::new(frame.origin(), -frame.z_direction(), frame.x_direction()).unwrap();
    let ellipse = Ellipse::from_frame(mirrored, 2.0, 1.0).unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&ellipse.into(), Tolerance::DEFAULT)
        .unwrap();
    assert_consistent(
        &uv_curve,
        &plane,
        |t| ellipse.point_at(t),
        &[0.0, 1.0, 2.5, 5.0],
    );
    let parabola = Parabola::from_frame(mirrored, 0.8).unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&parabola.into(), Tolerance::DEFAULT)
        .unwrap();
    assert_consistent(
        &uv_curve,
        &plane,
        |t| parabola.point_at(t),
        &[-2.0, 0.0, 1.7],
    );
}

#[test]
fn test_parabola_and_hyperbola_on_plane_map_to_their_2d_types() {
    let (plane, frame) = tilted_plane();
    let apex = frame.origin() - 2.0 * frame.x_direction() + frame.y_direction();
    let x_hint = -frame.y_direction();
    let parabola = Parabola::new(apex, frame.z_direction(), x_hint, 0.75).unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&parabola.into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Parabola(image) = uv_curve else {
        panic!("expected a Parabola2D, got {uv_curve:?}");
    };
    assert_close(image.focal_distance(), 0.75);
    assert_close(image.apex().x, -2.0);
    assert_close(image.apex().y, 1.0);
    assert_consistent(
        &uv_curve,
        &plane,
        |t| parabola.point_at(t),
        &[-3.0, 0.0, 1.7, 4.1],
    );

    let hyperbola = Hyperbola::new(apex, frame.z_direction(), x_hint, 2.0, 3.0).unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&hyperbola.into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Hyperbola(image) = uv_curve else {
        panic!("expected a Hyperbola2D, got {uv_curve:?}");
    };
    assert_close(image.major_radius(), 2.0);
    assert_close(image.minor_radius(), 3.0);
    assert_consistent(
        &uv_curve,
        &plane,
        |t| hyperbola.point_at(t),
        &[-1.5, 0.0, 1.7, 4.1],
    );
}

#[test]
fn test_conics_off_the_plane_are_not_on_surface() {
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let tol = Tolerance::DEFAULT;
    // Parallel plane, tilted plane, perpendicular plane.
    for (origin, normal, x) in [
        (Point::new(0.0, 0.0, 1.0), Vector::Z, Vector::X),
        (Point::ORIGIN, Vector::new(0.0, 0.1, 1.0), Vector::X),
        (Point::ORIGIN, Vector::X, Vector::Y),
    ] {
        let ellipse = Ellipse::new(origin, normal, x, 3.0, 1.5).unwrap();
        assert_eq!(
            plane.curve_3d_to_uv(&ellipse.into(), tol),
            Err(Curve3DToUvError::CurveNotOnSurface)
        );
        let parabola = Parabola::new(origin, normal, x, 1.0).unwrap();
        assert_eq!(
            plane.curve_3d_to_uv(&parabola.into(), tol),
            Err(Curve3DToUvError::CurveNotOnSurface)
        );
        let hyperbola = Hyperbola::new(origin, normal, x, 2.0, 1.0).unwrap();
        assert_eq!(
            plane.curve_3d_to_uv(&hyperbola.into(), tol),
            Err(Curve3DToUvError::CurveNotOnSurface)
        );
    }
}

#[test]
fn test_conic_tilt_follows_the_curve_extent() {
    // Tilted 1e-5 rad, a radius-10 ellipse strays 1e-4 from the plane
    // (inside confusion 1e-3, outside the default), while an unbounded
    // parabola strays further and is rejected at both.
    let loose = Tolerance {
        confusion: 1e-3,
        ..Tolerance::DEFAULT
    };
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let normal = Vector::new(0.0, 1e-5, 1.0);
    let ellipse = Ellipse::new(Point::ORIGIN, normal, Vector::X, 10.0, 5.0).unwrap();
    assert!(matches!(
        plane.curve_3d_to_uv(&ellipse.into(), loose),
        Ok(Curve2D::Ellipse(_))
    ));
    assert_eq!(
        plane.curve_3d_to_uv(&ellipse.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
    let parabola = Parabola::new(Point::ORIGIN, normal, Vector::X, 1.0).unwrap();
    assert_eq!(
        plane.curve_3d_to_uv(&parabola.into(), loose),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
}

#[test]
fn test_conics_and_bsplines_on_curved_surfaces_are_not_analytic() {
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 3.0).unwrap();
    let tol = Tolerance::DEFAULT;
    let ellipse = Ellipse::new(Point::ORIGIN, Vector::Z, Vector::X, 2.0, 1.0).unwrap();
    let parabola = Parabola::new(Point::ORIGIN, Vector::Z, Vector::X, 1.0).unwrap();
    let hyperbola = Hyperbola::new(Point::ORIGIN, Vector::Z, Vector::X, 2.0, 1.0).unwrap();
    let poles = vec![Point::new(2.0, 0.0, 0.0), Point::new(2.0, 1.0, 1.0)];
    let spline = BSplineCurve::new(1, poles, vec![0.0, 1.0], vec![2, 2], false).unwrap();
    for surface in [crate::Surface::from(cylinder), crate::Surface::from(sphere)] {
        let expected = Err(Curve3DToUvError::NotAnalytic);
        assert_eq!(surface.curve_3d_to_uv(&ellipse.into(), tol), expected);
        assert_eq!(surface.curve_3d_to_uv(&parabola.into(), tol), expected);
        assert_eq!(surface.curve_3d_to_uv(&hyperbola.into(), tol), expected);
        assert_eq!(
            surface.curve_3d_to_uv(&spline.clone().into(), tol),
            expected
        );
    }
}

#[test]
fn test_bspline_on_plane_maps_poles_and_keeps_weights_and_knots() {
    let (plane, frame) = tilted_plane();
    let at = |u: f64, v: f64| frame.origin() + u * frame.x_direction() + v * frame.y_direction();
    let local = [(0.0, 0.0), (1.0, 2.0), (3.0, 2.5), (4.0, -1.0)];
    let poles: Vec<Point> = local.iter().map(|&(u, v)| at(u, v)).collect();
    let weights = vec![1.0, 0.5, 2.0, 1.5];
    let knots = vec![0.0, 1.0, 2.5];
    let mults = vec![3, 1, 3];
    let curve = BSplineCurve::new_rational(
        2,
        poles,
        weights.clone(),
        knots.clone(),
        mults.clone(),
        false,
    )
    .unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&curve.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::BSpline(image) = &uv_curve else {
        panic!("expected a BSplineCurve2D, got {uv_curve:?}");
    };
    assert_eq!(image.degree(), 2);
    assert_eq!(image.knots(), knots.as_slice());
    assert_eq!(image.multiplicities(), mults.as_slice());
    assert_eq!(image.weights(), Some(weights.as_slice()));
    for (pole, &(u, v)) in image.poles().iter().zip(&local) {
        assert_close(pole.x, u);
        assert_close(pole.y, v);
    }
    assert_consistent(
        &uv_curve,
        &plane,
        |t| curve.point_at(t),
        &[0.0, 0.3, 1.0, 1.9, 2.5],
    );
}

#[test]
fn test_bezier_on_plane_maps_poles_and_keeps_weights() {
    let (plane, frame) = tilted_plane();
    let at = |u: f64, v: f64| frame.origin() + u * frame.x_direction() + v * frame.y_direction();
    let local = [(0.0, 0.0), (1.0, 2.0), (3.0, -1.0)];
    let poles: Vec<Point> = local.iter().map(|&(u, v)| at(u, v)).collect();
    let weights = vec![1.0, 0.5, 2.0];
    let curve = BezierCurve::new_rational(2, poles, weights.clone()).unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&curve.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Bezier(image) = &uv_curve else {
        panic!("expected a BezierCurve2D, got {uv_curve:?}");
    };
    assert_eq!(image.weights(), Some(weights.as_slice()));
    for (pole, &(u, v)) in image.poles().iter().zip(&local) {
        assert_close(pole.x, u);
        assert_close(pole.y, v);
    }
    assert_consistent(
        &uv_curve,
        &plane,
        |t| curve.point_at(t),
        &[0.0, 0.3, 0.5, 0.8, 1.0],
    );
}

#[test]
fn test_bezier_off_the_plane_or_on_a_curved_surface_is_refused() {
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let raised = BezierCurve::new(
        1,
        vec![Point::new(0.0, 0.0, 0.0), Point::new(1.0, 0.0, 0.1)],
    )
    .unwrap();
    assert_eq!(
        plane.curve_3d_to_uv(&raised.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let generator = BezierCurve::new(
        1,
        vec![Point::new(1.0, 0.0, 0.0), Point::new(1.0, 0.0, 1.0)],
    )
    .unwrap();
    assert_eq!(
        cylinder.curve_3d_to_uv(&generator.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_periodic_bspline_on_plane_stays_periodic() {
    let plane = Plane::new(Point::new(0.0, 0.0, 2.0), Vector::Z).unwrap();
    let poles = vec![
        Point::new(1.0, 0.0, 2.0),
        Point::new(0.0, 1.0, 2.0),
        Point::new(-1.0, 0.0, 2.0),
        Point::new(0.0, -1.0, 2.0),
    ];
    let curve = BSplineCurve::new(
        2,
        poles,
        vec![0.0, 1.0, 2.0, 3.0, 4.0],
        vec![1, 1, 1, 1, 1],
        true,
    )
    .unwrap();
    let uv_curve = plane
        .curve_3d_to_uv(&curve.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::BSpline(image) = &uv_curve else {
        panic!("expected a BSplineCurve2D, got {uv_curve:?}");
    };
    assert!(image.is_periodic());
    assert_consistent(
        &uv_curve,
        &plane,
        |t| curve.point_at(t),
        &[0.0, 0.5, 2.2, 3.9, 5.0],
    );
}

#[test]
fn test_bspline_leaving_the_plane_is_not_on_surface() {
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let poles = vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 1.0, 0.0),
        Point::new(2.0, 0.0, 1e-3),
    ];
    let curve = BSplineCurve::new(2, poles, vec![0.0, 1.0], vec![3, 3], false).unwrap();
    assert_eq!(
        plane.curve_3d_to_uv(&curve.clone().into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
    let loose = Tolerance {
        confusion: 1e-2,
        ..Tolerance::DEFAULT
    };
    assert!(matches!(
        plane.curve_3d_to_uv(&curve.clone().into(), loose),
        Ok(Curve2D::BSpline(_))
    ));
}

fn assert_close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "expected {b}, got {a}");
}

// ---- iso-curves of swept surfaces (#221) ----

/// Asserts that `uv_curve` traces `curve` on `surface` in its parameter.
fn assert_traces(
    surface: &impl ParametricSurface,
    uv_curve: &Curve2D,
    curve: &crate::Curve,
    parameters: &[f64],
) {
    for &t in parameters {
        let uv = uv_curve.point_at(t);
        let gap = surface.point_at(uv.x, uv.y).distance(curve.point_at(t));
        assert!(gap < 1e-12, "{gap:e} at t = {t}");
    }
}

fn slanted_extrusion() -> crate::ExtrusionSurface {
    let profile = Ellipse::new(Point::ORIGIN, Vector::Z, Vector::X, 3.0, 1.0).unwrap();
    crate::ExtrusionSurface::new(profile.into(), Vector::new(0.3, -0.2, 1.0)).unwrap()
}

fn torus_of_revolution() -> crate::RevolutionSurface {
    let tube = Circle::new(Point::new(3.0, 0.0, 0.0), Vector::Y, 1.0).unwrap();
    let axis = crate::Axis::new(Point::ORIGIN, Vector::Z).unwrap();
    crate::RevolutionSurface::new(tube.into(), axis).unwrap()
}

#[test]
fn test_generator_line_of_an_extrusion_is_a_u_iso_line() {
    let surface = slanted_extrusion();
    let foot = surface.profile().point_at(1.2);
    for sense in [1.0, -1.0] {
        let line: crate::Curve = Line::new(
            foot + 0.5 * surface.direction(),
            sense * surface.direction(),
        )
        .unwrap()
        .into();
        let uv_curve = surface.curve_3d_to_uv(&line, Tolerance::DEFAULT).unwrap();
        let Curve2D::Line(uv_line) = &uv_curve else {
            panic!("expected a line, got {uv_curve:?}");
        };
        assert!((uv_line.origin().x - 1.2).abs() < 1e-9);
        assert_eq!(uv_line.direction().x, 0.0);
        assert_traces(&surface, &uv_curve, &line, &[-3.0, 0.0, 2.5]);
    }
    let beside: crate::Curve = Line::new(
        foot + Vector::new(0.0, 0.0, 0.0) + 5.0 * Vector::X,
        surface.direction(),
    )
    .unwrap()
    .into();
    assert_eq!(
        surface.curve_3d_to_uv(&beside, Tolerance::DEFAULT),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
}

#[test]
fn test_translated_profile_of_an_extrusion_is_a_v_iso_line() {
    let surface = slanted_extrusion();
    let shift = crate::Transform::translation(2.5 * surface.direction());
    let carried = surface.profile().transformed(shift).unwrap();
    let uv_curve = surface
        .curve_3d_to_uv(&carried, Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Line(uv_line) = &uv_curve else {
        panic!("expected a line, got {uv_curve:?}");
    };
    assert_eq!(uv_line.direction(), Vector2D::new(1.0, 0.0));
    assert!(uv_line.origin().distance(Point2D::new(0.0, 2.5)) < 1e-12);
    assert_traces(&surface, &uv_curve, &carried, &[0.0, 1.0, 4.0]);
    // The same ellipse started elsewhere runs in another parameter.
    let turned = Ellipse::new(Point::ORIGIN, Vector::Z, -Vector::X, 3.0, 1.0)
        .unwrap()
        .transformed(shift)
        .unwrap();
    assert_eq!(
        surface.curve_3d_to_uv(&turned.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_parallel_circle_of_a_revolution_is_a_v_iso_line() {
    let surface = torus_of_revolution();
    let height = 0.6_f64;
    let radius = 3.0 + (1.0 - height * height).sqrt();
    for normal in [Vector::Z, -Vector::Z] {
        let circle: crate::Curve = Circle::new(Point::new(0.0, 0.0, height), normal, radius)
            .unwrap()
            .into();
        let uv_curve = surface.curve_3d_to_uv(&circle, Tolerance::DEFAULT).unwrap();
        let Curve2D::Line(uv_line) = &uv_curve else {
            panic!("expected a line, got {uv_curve:?}");
        };
        assert_eq!(uv_line.direction(), Vector2D::new(normal.z, 0.0));
        assert_traces(&surface, &uv_curve, &circle, &[0.0, 1.0, 2.0, 5.5]);
    }
    let wider: crate::Curve = Circle::new(Point::new(0.0, 0.0, height), Vector::Z, radius + 0.1)
        .unwrap()
        .into();
    assert_eq!(
        surface.curve_3d_to_uv(&wider, Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_meridian_of_a_revolution_is_a_u_iso_line() {
    let surface = torus_of_revolution();
    for angle in [1.0, 4.0, -0.5] {
        let meridian = surface.u_iso(angle).unwrap();
        let uv_curve = surface
            .curve_3d_to_uv(&meridian, Tolerance::DEFAULT)
            .unwrap();
        let Curve2D::Line(uv_line) = &uv_curve else {
            panic!("expected a line, got {uv_curve:?}");
        };
        assert!((uv_line.origin().x - in_period(angle, 0.0, TAU)).abs() < 1e-12);
        assert_eq!(uv_line.direction(), Vector2D::new(0.0, 1.0));
        assert_traces(&surface, &uv_curve, &meridian, &[0.0, 1.0, 3.0, 6.0]);
    }
}

// ---- trimmed curves judged over their own range, parallels by atan2 (#536) ----

/// `direction` turned by `angle` towards a fixed side direction.
fn tilted(direction: Vector, angle: f64) -> Vector {
    let unit = direction.normalized().unwrap();
    let side = unit.cross(Vector::new(0.3, 0.7, 0.1)).normalized().unwrap();
    unit * angle.cos() + side * angle.sin()
}

/// The UV curve of `line` trimmed to `range` on `surface`.
fn trimmed_line_to_uv(
    surface: &impl ParametricSurface,
    line: Line,
    (start, end): (f64, f64),
) -> Result<crate::TrimmedCurve2D, Curve3DToUvError> {
    let piece = TrimmedCurve::new(line.into(), start, end).unwrap();
    surface.trimmed_curve_3d_to_uv(&piece, Tolerance::DEFAULT)
}

/// `surface(uv(t))` is within `within` of `line(t)` across `range`.
fn assert_piece_traces(
    surface: &impl ParametricSurface,
    uv: &crate::TrimmedCurve2D,
    line: Line,
    (start, end): (f64, f64),
    within: f64,
) {
    for k in 0..=16 {
        let t = start + (end - start) * f64::from(k) / 16.0;
        let at = uv.point_at(t);
        let gap = surface.point_at(at.x, at.y).distance(line.point_at(t));
        assert!(gap <= within, "t {t}: {gap:e}");
    }
}

#[test]
fn test_a_trimmed_generator_tilted_within_the_tolerance_over_its_length_maps() {
    // Tilted 1e-10 rad, a generator 17.6 long strays 8.8e-10 from the
    // surface: inside the 1e-7 confusion over the edge, though not over
    // the model's reach the unbounded line spans.
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 0.7).unwrap();
    let cone = crate::Cone::new(Point::ORIGIN, Vector::Z, PI / 4.0, 0.0).unwrap();
    let slant = Vector::new(1.0, 0.0, 1.0);
    let range = (-8.8, 8.8);
    for angle in [1e-10, 5e-9] {
        let generator = Line::new(Point::new(0.7, 0.0, 0.0), tilted(Vector::Z, angle)).unwrap();
        let uv = trimmed_line_to_uv(&cylinder, generator, range).unwrap();
        assert_piece_traces(&cylinder, &uv, generator, range, 1e-7);
        let on_cone = Line::new(Point::new(0.25, 0.0, 0.25), tilted(slant, angle)).unwrap();
        let uv = trimmed_line_to_uv(&cone, on_cone, (-0.35, 0.35)).unwrap();
        assert_piece_traces(&cone, &uv, on_cone, (-0.35, 0.35), 1e-7);
    }
    // Over the whole line the same tilt is refused, as before.
    let generator = Line::new(Point::new(0.7, 0.0, 0.0), tilted(Vector::Z, 1e-10)).unwrap();
    assert_eq!(
        cylinder.curve_3d_to_uv(&generator.into(), Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
    // A tilt that strays past the tolerance over the edge stays refused.
    let generator = Line::new(Point::new(0.7, 0.0, 0.0), tilted(Vector::Z, 1e-6)).unwrap();
    assert!(trimmed_line_to_uv(&cylinder, generator, range).is_err());
}

#[test]
fn test_a_trimmed_generator_of_an_extrusion_tilted_within_the_tolerance_maps() {
    let profile = Circle::new(Point::ORIGIN, Vector::Z, 1.5).unwrap();
    let extrusion = crate::ExtrusionSurface::new(profile.into(), Vector::Z).unwrap();
    let generator = Line::new(Point::new(1.5, 0.0, 0.0), tilted(Vector::Z, 2e-9)).unwrap();
    let range = (0.0, 12.0);
    let uv = trimmed_line_to_uv(&extrusion, generator, range).unwrap();
    assert_piece_traces(&extrusion, &uv, generator, range, 1e-7);
}

#[test]
fn test_a_trimmed_line_is_judged_on_the_plane_over_its_own_range() {
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let range = (1000.0, 1001.0);
    // Crossing the plane in the middle of its range at 1e-9 rad: within
    // 5e-10 of it over the range, though 1e-6 off at its origin.
    let crossing = Line::new(
        Point::new(0.0, 0.0, -1000.5e-9),
        Vector::new(1.0, 0.0, 1e-9),
    )
    .unwrap();
    let uv = trimmed_line_to_uv(&plane, crossing, range).unwrap();
    assert_piece_traces(&plane, &uv, crossing, range, 1e-7);
    // On the plane at its origin and 1e-8 rad off it: 1e-5 away over the
    // range, though within the tolerance at the parameters near 0.
    let leaving = Line::new(Point::ORIGIN, Vector::new(1.0, 0.0, 1e-8)).unwrap();
    assert!(
        plane
            .curve_3d_to_uv(&leaving.into(), Tolerance::DEFAULT)
            .is_ok()
    );
    assert_eq!(
        trimmed_line_to_uv(&plane, leaving, range),
        Err(Curve3DToUvError::CurveNotOnSurface)
    );
}

#[test]
fn test_a_torus_top_parallel_a_few_ulps_below_the_tube_top_maps() {
    // asin(h / r) moves v by sqrt(2 δ / r) for a height δ short of the top:
    // 3e-15 short moved v by 4e-8 and the parallel's radius by 1.5e-7.
    for (major, minor) in [(5.0, 2.0), (2.654252931117211, 4.0)] {
        let torus =
            crate::Torus::new(Point::new(92.2, -40.2, -9.2), Vector::Z, major, minor).unwrap();
        for below in [0.0, 1e-15, 3e-15, 1e-13] {
            for side in [1.0, -1.0] {
                let center = Point::new(92.2, -40.2, -9.2 + side * (minor - below));
                let parallel = Circle::new(center, Vector::Z, major).unwrap();
                let uv_curve = torus
                    .curve_3d_to_uv(&parallel.into(), Tolerance::DEFAULT)
                    .unwrap_or_else(|e| panic!("({major}, {minor}) {below:e} {side}: {e}"));
                let Curve2D::Line(line) = &uv_curve else {
                    panic!("expected a line, got {uv_curve:?}");
                };
                let v = line.origin().y;
                let expected = if side > 0.0 { PI / 2.0 } else { 3.0 * PI / 2.0 };
                assert!((v - expected).abs() < 1e-6, "{below:e} {side}: v {v}");
            }
        }
    }
}

#[test]
fn test_a_sphere_parallel_next_to_a_pole_maps() {
    // A parallel 1e-8 rad from the north pole of a sphere of radius 100:
    // its height rounds to the radius, so asin(h / R) put it on the pole,
    // 1e-6 from the circle.
    let sphere = Sphere::new(Point::ORIGIN, 100.0).unwrap();
    for latitude in [PI / 2.0 - 1e-8, -(PI / 2.0 - 1e-8), PI / 2.0 - 1e-4, 0.3] {
        let parallel = Circle::new(
            Point::new(0.0, 0.0, 100.0 * f64::sin(latitude)),
            Vector::Z,
            100.0 * f64::cos(latitude),
        )
        .unwrap();
        let uv_curve = sphere
            .curve_3d_to_uv(&parallel.into(), Tolerance::DEFAULT)
            .unwrap_or_else(|e| panic!("latitude {latitude}: {e}"));
        let Curve2D::Line(line) = &uv_curve else {
            panic!("expected a line, got {uv_curve:?}");
        };
        assert!(
            (line.origin().y - latitude).abs() < 1e-12,
            "latitude {latitude}: v {}",
            line.origin().y
        );
    }
}

// ---- iso-curves of B-spline and Bézier surfaces (#537) ----

/// A bicubic saddle over [0, 1]².
fn saddle() -> crate::BSplineSurface {
    let poles = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let (x, y) = (f64::from(i), f64::from(j));
                    Point::new(x, y, 0.3 * ((x - 1.5).powi(2) - (y - 1.5).powi(2)))
                })
                .collect()
        })
        .collect();
    crate::BSplineSurface::new(
        3,
        3,
        poles,
        vec![0.0, 1.0],
        vec![4, 4],
        vec![0.0, 1.0],
        vec![4, 4],
        false,
        false,
    )
    .unwrap()
}

/// A cubic in u, straight in v, its rulings `length` long.
fn ruled(length: f64) -> crate::BSplineSurface {
    let poles = (0..4)
        .map(|i| {
            let x = f64::from(i);
            (0..2)
                .map(|j| Point::new(x, length * f64::from(j), 0.5 * x * x))
                .collect()
        })
        .collect();
    crate::BSplineSurface::new(
        3,
        1,
        poles,
        vec![0.0, 1.0],
        vec![4, 4],
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap()
}

/// A tube periodic in u over [0, 6], straight in v over [0, 1].
fn periodic_tube() -> crate::BSplineSurface {
    let poles = (0..6)
        .map(|k| {
            let angle = f64::from(k) * PI / 3.0;
            let (sin, cos) = angle.sin_cos();
            vec![
                Point::new(2.0 * cos, 2.0 * sin, 0.0),
                Point::new(2.2 * cos, 2.2 * sin, 3.0),
            ]
        })
        .collect();
    let knots = (0..7).map(f64::from).collect();
    crate::BSplineSurface::new(
        2,
        1,
        poles,
        knots,
        vec![1; 7],
        vec![0.0, 1.0],
        vec![2, 2],
        true,
        false,
    )
    .unwrap()
}

/// `surface(uv(t))` is `curve(t)` within 1e-12 at 17 parameters over `range`.
fn assert_iso_traces(
    surface: &impl ParametricSurface,
    uv: &impl ParametricCurve2D,
    curve: &impl ParametricCurve,
    (start, end): (f64, f64),
) {
    for k in 0..=16 {
        let t = start + (end - start) * f64::from(k) / 16.0;
        let at = uv.point_at(t);
        let gap = surface.point_at(at.x, at.y).distance(curve.point_at(t));
        assert!(gap <= 1e-12, "t {t}: {gap:e}");
    }
}

#[test]
fn test_the_iso_curves_of_a_bspline_surface_map_to_lines() {
    let surface = saddle();
    let u_iso = surface.u_iso(0.3).unwrap();
    let uv = surface
        .curve_3d_to_uv(&u_iso.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Line(line) = uv else {
        panic!("{uv:?}")
    };
    assert!((line.origin().x - 0.3).abs() < 1e-12 && line.direction().x == 0.0);
    assert_iso_traces(&surface, &line, &u_iso, (0.0, 1.0));

    let v_iso = surface.v_iso(0.7).unwrap();
    let uv = surface
        .curve_3d_to_uv(&v_iso.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    let Curve2D::Line(line) = uv else {
        panic!("{uv:?}")
    };
    assert!((line.origin().y - 0.7).abs() < 1e-12 && line.direction().y == 0.0);
    assert_iso_traces(&surface, &line, &v_iso, (0.0, 1.0));
}

#[test]
fn test_a_piece_of_an_iso_curve_maps_over_its_range() {
    let surface = saddle();
    let u_iso = surface.u_iso(0.3).unwrap();
    let piece = TrimmedCurve::new(u_iso.clone().into(), 0.2, 0.8).unwrap();
    let uv = surface
        .trimmed_curve_3d_to_uv(&piece, Tolerance::DEFAULT)
        .unwrap();
    assert!(matches!(uv.basis(), Curve2D::Line(_)), "{uv:?}");
    assert_iso_traces(&surface, &uv, &u_iso, (0.2, 0.8));
}

#[test]
fn test_a_ruling_maps_to_a_line_at_unit_speed_and_to_a_segment_otherwise() {
    let unit = ruled(1.0);
    let ruling = Line::new(unit.point_at(0.4, 0.0), Vector::new(0.0, 1.0, 0.0)).unwrap();
    let uv = trimmed_line_to_uv(&unit, ruling, (0.0, 1.0)).unwrap();
    assert!(matches!(uv.basis(), Curve2D::Line(_)), "{uv:?}");
    assert_iso_traces(&unit, &uv, &ruling, (0.0, 1.0));

    // Rulings 2.5 long: v runs at 0.4 per unit of the line's parameter.
    let long = ruled(2.5);
    let ruling = Line::new(long.point_at(0.4, 0.0), Vector::new(0.0, 1.0, 0.0)).unwrap();
    let uv = trimmed_line_to_uv(&long, ruling, (0.5, 2.0)).unwrap();
    let Curve2D::BSpline(segment) = uv.basis() else {
        panic!("{uv:?}")
    };
    assert_eq!((segment.degree(), segment.poles().len()), (1, 2));
    assert_iso_traces(&long, &uv, &ruling, (0.5, 2.0));
}

#[test]
fn test_the_iso_curves_of_a_bezier_surface_map_to_lines() {
    let poles = (0..3)
        .map(|i| {
            (0..3)
                .map(|j| Point::new(f64::from(i), f64::from(j), f64::from(i * j)))
                .collect()
        })
        .collect();
    let surface = crate::BezierSurface::new(2, 2, poles).unwrap();
    let iso = surface.v_iso(0.25).unwrap();
    let uv = surface
        .curve_3d_to_uv(&iso.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    assert!(matches!(uv, Curve2D::Line(_)), "{uv:?}");
    assert_iso_traces(&surface, &uv, &iso, (0.0, 1.0));
}

#[test]
fn test_iso_curves_across_the_seam_of_a_periodic_surface_map() {
    let surface = periodic_tube();
    // The whole parallel starts and ends on the seam.
    let loop_ = surface.v_iso(0.5).unwrap();
    let uv = surface
        .curve_3d_to_uv(&loop_.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    assert!(matches!(uv, Curve2D::Line(_)), "{uv:?}");
    assert_iso_traces(&surface, &uv, &loop_, (0.0, 6.0));

    // An arc across the seam ends a period past where it inverts.
    let arc = TrimmedCurve::new(loop_.clone().into(), 5.0, 7.0).unwrap();
    let uv = surface
        .trimmed_curve_3d_to_uv(&arc, Tolerance::DEFAULT)
        .unwrap();
    assert_iso_traces(&surface, &uv, &arc, (5.0, 7.0));

    // The generator on the seam.
    let seam = surface.u_iso(0.0).unwrap();
    let uv = surface
        .curve_3d_to_uv(&seam.clone().into(), Tolerance::DEFAULT)
        .unwrap();
    assert_iso_traces(&surface, &uv, &seam, (0.0, 1.0));
}

#[test]
fn test_curves_off_the_iso_curves_of_a_bspline_surface_stay_refused() {
    let surface = saddle();
    let tol = Tolerance::DEFAULT;
    // Lifted off the surface by 1e-5.
    let lifted = surface
        .u_iso(0.3)
        .unwrap()
        .transformed(crate::Transform::translation(Vector::new(0.0, 0.0, 1e-5)))
        .unwrap();
    assert_eq!(
        surface.curve_3d_to_uv(&lifted.into(), tol),
        Err(Curve3DToUvError::NotAnalytic)
    );
    // On the surface but across the iso-curves: its diagonal, where z is 0.
    let diagonal = Line::new(Point::ORIGIN, Vector::new(1.0, 1.0, 0.0)).unwrap();
    let length = 3.0 * std::f64::consts::SQRT_2;
    assert!(surface.contains(diagonal.point_at(0.3 * length), tol));
    let piece = TrimmedCurve::new(diagonal.into(), 0.0, length).unwrap();
    assert_eq!(
        surface.trimmed_curve_3d_to_uv(&piece, tol),
        Err(Curve3DToUvError::NotAnalytic)
    );
    // An unbounded line never lies on a bounded surface.
    let ruling = Line::new(ruled(1.0).point_at(0.4, 0.0), Vector::Y).unwrap();
    assert_eq!(
        ruled(1.0).curve_3d_to_uv(&ruling.into(), tol),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_a_circle_on_a_rational_surface_is_not_affine_in_its_parameter() {
    // A quarter of a cylinder as a rational quadratic: its parallels are
    // circles, but their angle is not affine in u.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let column = |x: f64, y: f64| vec![Point::new(x, y, 0.0), Point::new(x, y, 1.0)];
    let surface = crate::BSplineSurface::new_rational(
        2,
        1,
        vec![column(1.0, 0.0), column(1.0, 1.0), column(0.0, 1.0)],
        vec![vec![1.0, 1.0], vec![w, w], vec![1.0, 1.0]],
        vec![0.0, 1.0],
        vec![3, 3],
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap();
    let quarter = TrimmedCurve::new(
        Circle::new(Point::new(0.0, 0.0, 0.5), Vector::Z, 1.0)
            .unwrap()
            .into(),
        0.0,
        PI / 2.0,
    )
    .unwrap();
    assert_eq!(
        surface.trimmed_curve_3d_to_uv(&quarter, Tolerance::DEFAULT),
        Err(Curve3DToUvError::NotAnalytic)
    );
}

#[test]
fn test_angles_are_read_at_any_scale() {
    // Radii below 1e-9 read as angle zero, whatever the tolerance.
    let tol = Tolerance {
        confusion: 1e-17,
        ..Tolerance::DEFAULT
    };
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1e-10).unwrap();
    let ruling = cylinder.u_iso(1.0).unwrap();
    let Ok(Curve2D::Line(uv)) = cylinder.curve_3d_to_uv(&crate::Curve::from(ruling), tol) else {
        panic!("a ruling is an iso line");
    };
    assert!((uv.origin().x - 1.0).abs() < 1e-9, "{uv:?}");
}
