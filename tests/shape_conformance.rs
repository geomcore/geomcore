//! The shared methods of the shape traits agree with each other on every
//! sample of every shape enum (`tests/common/samples.rs`), on trimmed
//! pieces of the curves and on the elementary enums: the tangent, the
//! curvature and the normal follow from the derivatives, the batch
//! methods return what the single ones do, a periodic shape is closed,
//! and a point of the shape projects onto itself at distance 0.

mod common;

use common::samples::{
    curves, curves_2d, parameters, surface_parameters, surfaces, trimmed, trimmed_2d, trimmed_range,
};
use geomcore::prelude::*;
use geomcore::{Point, Point2D, Surface, Tolerance, TrimmedSurface};
use std::fmt::Debug;

const TOL: Tolerance = Tolerance::DEFAULT;

/// `actual` is `expected` within `1e-9` relative to the larger of 1 and
/// `|expected|`.
#[track_caller]
fn assert_close(actual: f64, expected: f64, context: &str) {
    assert!(
        (actual - expected).abs() <= 1e-9 * expected.abs().max(1.0),
        "{context}: {actual} != {expected}"
    );
}

fn check_curve<C: PointExtrema + Debug>(curve: &C) {
    let us = parameters(curve.bounds());
    let points = curve.points_at(&us);
    assert!(!curve.is_periodic() || curve.is_closed(TOL), "{curve:?}");
    assert_eq!(curve.is_periodic(), curve.period().is_some(), "{curve:?}");
    for (&u, &point) in us.iter().zip(&points) {
        let context = format!("{curve:?} at {u}");
        assert_eq!(point, curve.point_at(u), "points_at: {context}");
        let (_, first, second) = curve.second_derivatives(u);
        let tangent = curve.tangent(u, TOL).unwrap();
        assert!(
            (tangent - first.normalized().unwrap()).magnitude() < 1e-15,
            "tangent: {context}"
        );
        let curvature = curve.curvature(u, TOL).unwrap();
        let speed = first.magnitude();
        let expected = first.cross(second).magnitude() / (speed * speed * speed);
        assert_close(curvature, expected, &format!("curvature: {context}"));
        if let Some(center) = curve.curvature_center(u, TOL) {
            assert_close(
                center.distance(point) * curvature,
                1.0,
                &format!("curvature center: {context}"),
            );
        }
        let projection = curve.project_point(point, TOL);
        assert!(projection.distance < 1e-9, "projection: {context}");
        assert!(projection.point.distance(point) < 1e-9, "{context}");
        let foot = curve.point_at(projection.parameter);
        assert!(foot.distance(point) < 1e-9, "projection: {context}");
        assert!(curve.contains(point, TOL), "contains: {context}");
        let parameter = curve.parameter_of(point, TOL);
        assert!(
            curve.point_at(parameter).distance(point) < 1e-9,
            "parameter_of: {context}"
        );
    }
    let projections: Vec<_> = points
        .iter()
        .map(|&p| curve.project_point(p, TOL))
        .collect();
    assert_eq!(curve.project_points(&points, TOL), projections, "{curve:?}");
}

fn check_curve_2d<C: PointExtrema2D + Debug>(curve: &C) {
    let us = parameters(curve.bounds());
    let points = curve.points_at(&us);
    assert!(!curve.is_periodic() || curve.is_closed(TOL), "{curve:?}");
    assert_eq!(curve.is_periodic(), curve.period().is_some(), "{curve:?}");
    for (&u, &point) in us.iter().zip(&points) {
        let context = format!("{curve:?} at {u}");
        assert_eq!(point, curve.point_at(u), "points_at: {context}");
        let (_, first, second) = curve.second_derivatives(u);
        let tangent = curve.tangent(u, TOL).unwrap();
        assert!(
            (tangent - first.normalized().unwrap()).magnitude() < 1e-15,
            "tangent: {context}"
        );
        let curvature = curve.curvature(u, TOL).unwrap();
        let speed = first.magnitude();
        let expected = first.cross(second) / (speed * speed * speed);
        assert_close(curvature, expected, &format!("curvature: {context}"));
        if let Some(center) = curve.curvature_center(u, TOL) {
            assert_close(
                center.distance(point) * curvature.abs(),
                1.0,
                &format!("curvature center: {context}"),
            );
        }
        let projection = curve.project_point(point, TOL);
        assert!(projection.distance < 1e-9, "projection: {context}");
        assert!(projection.point.distance(point) < 1e-9, "{context}");
        let foot: Point2D = curve.point_at(projection.parameter);
        assert!(foot.distance(point) < 1e-9, "projection: {context}");
        assert!(curve.contains(point, TOL), "contains: {context}");
        let parameter = curve.parameter_of(point, TOL);
        assert!(
            curve.point_at(parameter).distance(point) < 1e-9,
            "parameter_of: {context}"
        );
    }
    let projections: Vec<_> = points
        .iter()
        .map(|&p| curve.project_point(p, TOL))
        .collect();
    assert_eq!(curve.project_points(&points, TOL), projections, "{curve:?}");
}

fn check_surface<S: ParametricSurface + Debug>(surface: &S) {
    let uvs = surface_parameters(surface);
    let points = surface.points_at(&uvs);
    assert!(
        surface.u_period().is_none() || surface.is_u_closed(TOL),
        "{surface:?}"
    );
    assert!(
        surface.v_period().is_none() || surface.is_v_closed(TOL),
        "{surface:?}"
    );
    for (&(u, v), &point) in uvs.iter().zip(&points) {
        let context = format!("{surface:?} at ({u}, {v})");
        assert_eq!(point, surface.point_at(u, v), "points_at: {context}");
        let (_, [su, sv]) = surface.first_derivatives(u, v);
        let normal = surface.normal(u, v, TOL).unwrap();
        let expected = su.cross(sv).normalized().unwrap();
        assert!((normal - expected).magnitude() < 1e-15, "normal: {context}");
        if let Some(curvatures) = surface.curvatures(u, v, TOL) {
            let (low, high) = (curvatures.min_curvature, curvatures.max_curvature);
            assert!(low <= high, "curvatures: {context}");
            assert_close(
                curvatures.mean,
                0.5 * (low + high),
                &format!("mean: {context}"),
            );
            assert_close(
                curvatures.gaussian,
                low * high,
                &format!("gaussian: {context}"),
            );
        }
        let projection = surface.project_point(point, TOL);
        assert!(projection.distance < 1e-9, "projection: {context}");
        assert!(projection.point.distance(point) < 1e-9, "{context}");
        let foot = surface.point_at(projection.u, projection.v);
        assert!(foot.distance(point) < 1e-9, "projection: {context}");
        assert!(surface.contains(point, TOL), "contains: {context}");
        let (found_u, found_v) = surface.parameters_of(point, TOL);
        assert!(
            surface.point_at(found_u, found_v).distance(point) < 1e-9,
            "parameters_of: {context}"
        );
    }
    let projections: Vec<_> = points
        .iter()
        .map(|&p: &Point| surface.project_point(p, TOL))
        .collect();
    assert_eq!(
        surface.project_points(&points, TOL),
        projections,
        "{surface:?}"
    );
}

fn trimmed_surface(surface: &Surface) -> TrimmedSurface<Surface> {
    TrimmedSurface::new(
        surface.clone(),
        trimmed_range(surface.u_bounds()),
        trimmed_range(surface.v_bounds()),
    )
    .unwrap()
}

/// A point with a NaN coordinate has no closest point on any surface.
#[test]
fn test_a_nan_point_projects_to_nothing_on_every_surface() {
    fn check<S: ParametricSurface + Debug>(surface: &S) {
        for point in [
            Point::new(f64::NAN, 0.0, 0.0),
            Point::new(0.0, f64::NAN, 0.0),
            Point::new(0.0, 0.0, f64::NAN),
        ] {
            let projection = surface.project_point(point, TOL);
            let fields = [
                projection.u,
                projection.v,
                projection.point.x,
                projection.distance,
            ];
            assert!(
                fields.iter().all(|x| x.is_nan()),
                "{surface:?} at {point:?}: {projection:?}"
            );
            assert!(!surface.contains(point, TOL), "{surface:?} at {point:?}");
        }
    }
    for surface in surfaces() {
        check(&surface);
        check(&trimmed_surface(&surface));
    }
}

#[test]
fn test_shared_methods_agree_on_every_curve() {
    for curve in curves() {
        check_curve(&curve);
        check_curve(&trimmed(&curve));
        if let Some(elementary) = curve.as_elementary() {
            check_curve(&elementary);
        }
    }
}

#[test]
fn test_shared_methods_agree_on_every_curve_2d() {
    for curve in curves_2d() {
        check_curve_2d(&curve);
        check_curve_2d(&trimmed_2d(&curve));
    }
}

#[test]
fn test_shared_methods_agree_on_every_surface() {
    for surface in surfaces() {
        check_surface(&surface);
        check_surface(&trimmed_surface(&surface));
        if let Some(elementary) = surface.as_elementary() {
            check_surface(&elementary);
        }
    }
}

/// Every order up to `highest_derivative_order` (at most 4) evaluates on
/// every surface sample and its elementary form, and a trimmed surface
/// reports its basis's order.
#[test]
fn test_every_order_up_to_the_highest_evaluates() {
    for surface in surfaces() {
        let highest = surface.highest_derivative_order();
        let elementary = surface.as_elementary();
        if let Some(elementary) = &elementary {
            assert_eq!(
                elementary.highest_derivative_order(),
                highest,
                "{surface:?}"
            );
        }
        let (u, v) = surface_parameters(&surface)[0];
        for order in 1..=highest.min(4) {
            for du in 0..=order {
                let d = surface.derivative(u, v, du, order - du);
                assert!(d.is_finite(), "{surface:?} at order ({du}, {})", order - du);
            }
        }
        let trimmed = trimmed_surface(&surface);
        assert_eq!(trimmed.highest_derivative_order(), highest, "{surface:?}");
    }
}
