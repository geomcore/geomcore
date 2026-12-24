//! A shape closed without a period (a circle trimmed to its whole turn, a
//! clamped spline whose ends meet) has the distance minima of the closed
//! shape: its seam is a point of it, not a border.

use std::f64::consts::TAU;

use geomcore::{
    BSplineCurve, Circle, Cylinder, Line, ParametricCurve, Point, Sphere, Tolerance, Torus,
    TrimmedCurve, TrimmedSurface, Vector, curve_curve_extrema, curve_surface_extrema,
    surface_surface_extrema,
};

const TOL: Tolerance = Tolerance::DEFAULT;

/// Poses of a second shape about the seam of the first and away from it.
fn poses() -> impl Iterator<Item = (Point, Vector)> {
    (0..12).map(|k| {
        let angle = 0.55 * f64::from(k);
        let center = Point::new(5.0 * angle.cos(), 5.0 * angle.sin(), 0.4);
        (center, Vector::new(0.3, angle.sin(), 1.0))
    })
}

fn assert_same(periodic: &[f64], whole_turn: &[f64], what: &str) {
    assert_eq!(
        periodic.len(),
        whole_turn.len(),
        "{what}: {periodic:?} against {whole_turn:?}"
    );
    for (a, b) in periodic.iter().zip(whole_turn) {
        assert!((a - b).abs() <= 1e-9, "{what}: {a} against {b}");
    }
}

#[test]
fn test_a_whole_turn_of_a_circle_has_the_minima_of_the_circle() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let whole = TrimmedCurve::new(circle, 0.0, TAU).unwrap();
    for (center, axis) in poses() {
        let line = Line::new(center, axis).unwrap();
        let other = Circle::new(center, axis, 1.0).unwrap();
        let sphere = Sphere::new(center, 1.0).unwrap();
        let cylinder = Cylinder::new(center, axis, 1.0).unwrap();
        let curves =
            |r: geomcore::CurveCurveExtrema| r.iter().map(|e| e.distance).collect::<Vec<_>>();
        let surfaces =
            |r: geomcore::CurveSurfaceExtrema| r.iter().map(|e| e.distance).collect::<Vec<_>>();
        assert_same(
            &curves(curve_curve_extrema(&circle, &line, TOL)),
            &curves(curve_curve_extrema(&whole, &line, TOL)),
            "line",
        );
        assert_same(
            &curves(curve_curve_extrema(&other, &circle, TOL)),
            &curves(curve_curve_extrema(&other, &whole, TOL)),
            "circle",
        );
        assert_same(
            &surfaces(curve_surface_extrema(&circle, &sphere, TOL)),
            &surfaces(curve_surface_extrema(&whole, &sphere, TOL)),
            "sphere",
        );
        assert_same(
            &surfaces(curve_surface_extrema(&circle, &cylinder, TOL)),
            &surfaces(curve_surface_extrema(&whole, &cylinder, TOL)),
            "cylinder",
        );
    }
}

#[test]
fn test_a_whole_turn_of_a_surface_has_the_minima_of_the_surface() {
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let whole = TrimmedSurface::new(torus, (0.0, TAU), (0.0, TAU)).unwrap();
    for (center, axis) in poses().step_by(3) {
        let far = Point::new(1.4 * center.x, 1.4 * center.y, 0.4);
        let circle = Circle::new(far, axis, 0.8).unwrap();
        let sphere = Sphere::new(far, 0.8).unwrap();
        let curve =
            |r: geomcore::CurveSurfaceExtrema| r.iter().map(|e| e.distance).collect::<Vec<_>>();
        let surface =
            |r: geomcore::SurfaceSurfaceExtrema| r.iter().map(|e| e.distance).collect::<Vec<_>>();
        assert_same(
            &curve(curve_surface_extrema(&circle, &torus, TOL)),
            &curve(curve_surface_extrema(&circle, &whole, TOL)),
            "circle",
        );
        assert_same(
            &surface(surface_surface_extrema(&torus, &sphere, TOL)),
            &surface(surface_surface_extrema(&whole, &sphere, TOL)),
            "sphere",
        );
    }
}

/// A closed spline whose corner, at its seam, points along `x`.
fn drop_with_its_corner_at(tip: Point) -> BSplineCurve {
    let poles = vec![
        tip,
        Point::new(0.0, 2.0, 0.0),
        Point::new(-3.0, 0.0, 0.0),
        Point::new(0.0, -2.0, 0.0),
        tip,
    ];
    BSplineCurve::new(3, poles, vec![0.0, 0.5, 1.0], vec![4, 1, 4], false).unwrap()
}

#[test]
fn test_a_corner_at_the_seam_is_one_minimum() {
    let drop = drop_with_its_corner_at(Point::new(3.0, 0.0, 0.0));
    let sphere = Sphere::new(Point::new(6.0, 0.0, 0.0), 1.0).unwrap();
    let line = Line::new(Point::new(6.0, 0.0, 0.0), Vector::Z).unwrap();
    let to_sphere = curve_surface_extrema(&drop, &sphere, TOL);
    assert_eq!(to_sphere.len(), 1, "{to_sphere:?}");
    assert!((to_sphere[0].distance - 2.0).abs() <= 1e-12);
    let to_line = curve_curve_extrema(&drop, &line, TOL);
    assert_eq!(to_line.len(), 1, "{to_line:?}");
    assert!((to_line[0].distance - 3.0).abs() <= 1e-12);
}

#[test]
fn test_the_ends_of_an_open_curve_stay_minima() {
    // The arc opens towards the sphere: both of its ends are nearest.
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let arc = TrimmedCurve::new(circle, 0.5, TAU - 0.5).unwrap();
    let sphere = Sphere::new(Point::new(6.0, 0.0, 0.0), 1.0).unwrap();
    let minima = curve_surface_extrema(&arc, &sphere, TOL);
    assert_eq!(minima.len(), 2, "{minima:?}");
    for minimum in &minima {
        let end = arc.point_at(0.5).distance(Point::new(6.0, 0.0, 0.0)) - 1.0;
        assert!((minimum.distance - end).abs() <= 1e-9);
    }
}
