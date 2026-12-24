//! Answers a third architecture review found wrong: a crossing lost beside
//! another, equal fit parameters, and solves that lost accuracy with the
//! distance from the origin or at a small angle.

use geomcore::prelude::*;
use geomcore::*;

const TOL: Tolerance = Tolerance::DEFAULT;

/// #583: the curve dips 1e-4 below the plane and comes back, in two spans.
#[test]
fn a_crossing_close_to_another_is_kept() {
    let curve = BSplineCurve::new(
        2,
        vec![
            Point::new(-1e-3, 0., 0.7e-3),
            Point::new(-0.5e-3, 0., 0.3e-3),
            Point::new(0., 0., -0.1e-3),
            Point::new(0., 0., 1.4e-3),
            Point::new(1e-3, 0., 1.6e-3),
            Point::new(50., 0., 50.),
            Point::new(100., 0., 100.),
        ],
        vec![-1., 0., 1., 2.],
        vec![3, 2, 2, 3],
        false,
    )
    .unwrap();
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let found = curve.intersect(&plane, TOL);
    let parameters: Vec<f64> = found.hits().iter().map(|h| h.curve_parameter).collect();
    // z = (-0.1 + 3 t - 1.3 t²)e-3 on the second span.
    let expected = [-0.125, (3.0 - 8.48_f64.sqrt()) / 2.6];
    assert_eq!(parameters.len(), 2, "{parameters:?}");
    for (t, e) in parameters.iter().zip(expected) {
        assert!((t - e).abs() < 1e-9, "{t} for {e}");
    }
    assert!(found.is_complete());
}

/// #584: a chord that vanishes in the length so far.
#[test]
fn points_whose_parameters_coincide_are_refused() {
    let points = [
        Point::new(1., 0., 0.),
        Point::ORIGIN,
        Point::new(1e-17, 0., 0.),
        Point::new(0., 1., 0.),
    ];
    assert!(matches!(
        BSplineCurve::interpolate(&points, 1, PointParametrization::Chordal),
        Err(BSplineConstructionError::ConfusedPoints)
    ));
}

/// #585: two planes 1.2e-5 rad apart through one point far from the origin.
#[test]
fn the_line_of_two_planes_far_from_the_origin_lies_on_both() {
    let p = Point::new(1e7, 2e7, 0.);
    let first = Plane::new(p, Vector::new(3., 4., 0.)).unwrap();
    for shift in [0.0, 1.0] {
        let q = p + Vector::new(4., -3., 2.) * shift;
        let second = Plane::new(q, Vector::new(3., 4.0001, 0.)).unwrap();
        let PlanePlaneIntersection::Line(line) = first.intersect_exact(&second, TOL) else {
            panic!("expected a line");
        };
        for plane in [&first, &second] {
            let away = plane.project_point(line.origin(), TOL).distance;
            assert!(away < 2e-8, "{away}");
        }
    }
}

/// #586: the axes meet at 2^-14 rad, exactly.
#[test]
fn equal_cylinders_meeting_at_a_small_angle_cross_in_two_ellipses() {
    let first = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let second = Cylinder::new(
        Point::new(0., 0., 1000.1),
        Vector::new(2f64.powi(-14), 0., 1.),
        1.0,
    )
    .unwrap();
    let CylinderCylinderIntersection::TwoEllipses(near, steep) =
        first.intersect_exact(&second, TOL)
    else {
        panic!("expected two ellipses");
    };
    for ellipse in [near, steep] {
        assert!((ellipse.minor_radius() - 1.0).abs() < 1e-12);
        let centre = ellipse.center();
        assert!(centre.distance(Point::new(0., 0., 1000.1)) < 1e-8);
        for k in 0..16 {
            let point = ellipse.point_at(k as f64 * 0.4);
            for cylinder in [&first, &second] {
                assert!(cylinder.project_point(point, TOL).distance < 1e-7);
            }
        }
    }
    assert!(first.intersect(&second, TOL).is_complete());
}

/// #587: a tilt within what the radius allows, on a revolution as on the
/// cylinder it is.
#[test]
fn a_slightly_tilted_parallel_has_its_line_on_a_revolution() {
    let circle = Circle::new(Point::ORIGIN, Vector::new(1e-9, 0., 1.), 1.0).unwrap();
    let axis = Axis::new(Point::ORIGIN, Vector::Z).unwrap();
    let profile = Line::new(Point::new(1., 0., 0.), Vector::Z).unwrap();
    let surface = RevolutionSurface::new(profile.into(), axis).unwrap();
    let uv_curve = surface.curve_3d_to_uv(&circle.into(), TOL).unwrap();
    assert!(matches!(uv_curve, Curve2D::Line(_)));
}

/// #588: the latitude beside the pole of a large sphere.
#[test]
fn a_meridian_arc_beside_a_pole_has_its_line() {
    let sphere = Sphere::new(Point::ORIGIN, 65536.0).unwrap();
    let frame = Frame::new(Point::ORIGIN, Vector::Y, Vector::Z).unwrap();
    let circle = Circle::from_frame(frame, 65536.0).unwrap();
    let arc = TrimmedCurve::new(Curve::from(circle), 0.0, 2e-6).unwrap();
    let uv_curve = sphere.trimmed_curve_3d_to_uv(&arc, TOL).unwrap();
    for t in [0.0, 1e-6, 2e-6] {
        let uv = uv_curve.point_at(t);
        assert!(sphere.point_at(uv.x, uv.y).distance(arc.point_at(t)) < 1e-9);
    }
}

/// #586: two lines crossing at 2^-14 rad, a thousand away from the point
/// each is given by: the crossing itself, not a point beside it that lies
/// on both within the tolerance.
#[test]
fn two_lines_at_a_small_angle_give_their_crossing() {
    let crossing = Point::new(0., 0., 1000.1);
    let slanted = Vector::new(2f64.powi(-14), 0., 1.);
    let first = Line::new(Point::ORIGIN, Vector::Z).unwrap();
    let second = Line::new(crossing - slanted * 3000.0, slanted).unwrap();
    let LineLineIntersection::Point(_, point, _) = first.intersect_exact(&second, TOL) else {
        panic!("expected a point");
    };
    assert!(point.distance(crossing) < 1e-7, "{point:?}");
}
