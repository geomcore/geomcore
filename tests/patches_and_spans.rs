//! Queries on a part of a shape: the boundary of a surface patch, a range
//! across the seam of a periodic spline, a flat piece far from the origin.

use std::f64::consts::PI;

use geomcore::prelude::*;
use geomcore::{
    BSplineCurve, BSplineCurve2D, Circle, Ellipse, ExtrusionSurface, Frame, Line, OffsetSurface,
    Point, Point2D, Tolerance, TrimmedCurve, TrimmedCurve2D, TrimmedSurface, Vector,
    curve_curve_extrema, intersect_curve_curve,
};

const TOL: Tolerance = Tolerance::DEFAULT;

#[test]
fn test_the_boundary_of_a_patch_is_searched_whole() {
    // A saw of a hundred teeth: samples of its edge fall on few of them.
    let poles = (0..=100)
        .map(|k| Point::new(f64::from(k), if k % 2 == 1 { 5.0 } else { 0.0 }, 0.0))
        .collect();
    let mut multiplicities = vec![1; 101];
    (multiplicities[0], multiplicities[100]) = (2, 2);
    let knots = (0..=100).map(f64::from).collect();
    let saw = BSplineCurve::new(1, poles, knots, multiplicities, false).unwrap();
    let wall = ExtrusionSurface::new(saw.into(), Vector::Z).unwrap();
    let patch = TrimmedSurface::new(wall, (0.0, 100.0), (0.0, 1.0)).unwrap();
    for tooth in (1..100).step_by(2).map(f64::from) {
        let foot = patch.project_point(Point::new(tooth, 6.0, -1.0), TOL);
        assert!((foot.distance - 2f64.sqrt()).abs() <= 1e-12, "{foot:?}");
        assert!(foot.point.distance(Point::new(tooth, 5.0, 0.0)) <= 1e-9);
    }
}

#[test]
fn test_a_corner_is_seen_in_every_period_of_a_spline() {
    let poles = vec![
        Point2D::new(1.0, 0.0),
        Point2D::new(2.0, 0.0),
        Point2D::new(3.0, 0.001),
        Point2D::new(3.0, 2.0),
        Point2D::new(0.0, 0.0),
    ];
    // A period that does not add up exactly.
    let knots: Vec<f64> = (0..=5).map(|k| 0.1 * f64::from(k)).collect();
    let curve = BSplineCurve2D::new(1, poles, knots, vec![1; 6], true).unwrap();
    let period = curve.period().unwrap();
    for turn in [-3.0, -1.0, 0.0, 1.0, 7.0] {
        let shift = turn * period;
        let piece = TrimmedCurve2D::new(curve.clone(), shift - 0.05, shift + 0.15).unwrap();
        let offset = piece.offset(0.01, 1e-4, TOL);
        assert!(offset.is_err(), "turn {turn}: the corner is smoothed over");
        // Beside the corner the piece is straight.
        let straight = TrimmedCurve2D::new(curve.clone(), shift + 0.02, shift + 0.08).unwrap();
        assert!(straight.offset(0.01, 1e-4, TOL).is_ok(), "turn {turn}");
    }
}

#[test]
fn test_a_flat_arc_far_from_the_origin_is_no_line() {
    let far = 1e7;
    let circle = Circle::from_frame(
        Frame::new(Point::new(far, 0.0, 0.0), Vector::Z, Vector::X).unwrap(),
        1.0,
    )
    .unwrap();
    let arc = TrimmedCurve::new(circle, 0.0, 0.006).unwrap();
    let line = Line::new(Point::new(far + 1.0 - 9e-6, 0.0, 0.0), Vector::Y).unwrap();
    let minima = curve_curve_extrema(&arc, &line, TOL);
    assert_eq!(minima.len(), 1, "{minima:?}");
    assert!(minima[0].distance <= TOL.confusion, "{minima:?}");
    assert_eq!(intersect_curve_curve(&arc, &line, TOL).hits().len(), 1);
}

#[test]
fn test_a_patch_of_an_offset_surface_has_a_box() {
    let ellipse = Ellipse::new(Point::ORIGIN, Vector::Z, Vector::X, 2.0, 1.0).unwrap();
    let wall = ExtrusionSurface::new(ellipse.into(), Vector::Z).unwrap();
    let offset = OffsetSurface::new(wall, 0.5).unwrap();
    let patch = TrimmedSurface::new(offset, (0.0, PI), (0.0, 1.0)).unwrap();
    let boxes = [
        patch.bounding_box().unwrap(),
        patch.tight_bounding_box(TOL).unwrap(),
    ];
    for i in 0..=16 {
        let point = patch.point_at(PI * f64::from(i) / 16.0, 0.5);
        assert!(boxes.iter().all(|b| b.encloses(point)), "{point:?}");
    }
}

#[test]
fn test_a_periodic_spline_at_not_a_number_is_not_a_number() {
    let poles = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
        .map(|(x, y)| Point::new(x, y, 0.0))
        .to_vec();
    let knots = (0..=4).map(f64::from).collect();
    let curve = BSplineCurve::new(2, poles, knots, vec![1; 5], true).unwrap();
    assert!(curve.point_at(f64::NAN).x.is_nan());
    assert!(curve.first_derivatives(f64::NAN).1.x.is_nan());
}
