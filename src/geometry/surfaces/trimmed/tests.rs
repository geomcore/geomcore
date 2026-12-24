use super::*;
use crate::{Cylinder, Plane, Sphere};
use std::f64::consts::{PI, TAU};

const TOL: Tolerance = Tolerance::DEFAULT;

fn cylinder() -> Cylinder {
    Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap()
}

#[test]
fn test_new_refuses_empty_non_finite_and_outside_ranges() {
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    assert_eq!(
        TrimmedSurface::new(plane, (0.0, f64::INFINITY), (0.0, 1.0)),
        Err(TrimmedSurfaceConstructionError::NonFinite)
    );
    assert_eq!(
        TrimmedSurface::new(plane, (0.0, 1.0), (2.0, 1.0)),
        Err(TrimmedSurfaceConstructionError::EmptyRange)
    );
    // The sphere's `v` runs from pole to pole only.
    assert_eq!(
        TrimmedSurface::new(sphere, (0.0, 1.0), (-2.0, 0.0)),
        Err(TrimmedSurfaceConstructionError::OutsideBasis)
    );
    assert_eq!(
        TrimmedSurface::new(cylinder(), (0.0, 7.0), (0.0, 1.0)),
        Err(TrimmedSurfaceConstructionError::ExceedsPeriod)
    );
    assert!(TrimmedSurface::new(cylinder(), (-1.0, 1.0), (0.0, 1.0)).is_ok());
    assert!(TrimmedSurface::new(cylinder(), (0.0, TAU), (0.0, 1.0)).is_ok());
}

#[test]
fn test_bounds_are_the_ranges_and_evaluation_is_the_basis() {
    let patch = cylinder()
        .trimmed((1.5 * PI, 2.5 * PI), (0.0, 2.0))
        .unwrap();
    assert_eq!(patch.u_bounds(), (1.5 * PI, 2.5 * PI));
    assert_eq!(patch.v_bounds(), (0.0, 2.0));
    assert_eq!(patch.u_period(), None);
    assert_eq!(patch.point_at(2.0, 1.0), cylinder().point_at(2.0, 1.0));
    assert!(
        patch
            .point_at(2.0 * PI, 1.0)
            .distance(cylinder().point_at(0.0, 1.0))
            <= 1e-12
    );
}

#[test]
fn test_parameters_of_shift_into_a_range_across_the_seam() {
    let patch = cylinder()
        .trimmed((1.5 * PI, 2.5 * PI), (0.0, 2.0))
        .unwrap();
    let point = cylinder().point_at(0.25 * PI, 1.0);
    let (u, v) = patch.parameters_of(point, TOL);
    assert!((u - 2.25 * PI).abs() <= 1e-12);
    assert!((v - 1.0).abs() <= 1e-12);
}

#[test]
fn test_project_point_lands_on_the_boundary_outside_the_ranges() {
    let patch = cylinder().trimmed((0.0, PI), (0.0, 2.0)).unwrap();
    // Above the patch: the closest point is on the top boundary curve.
    let above = patch.project_point(Point::new(0.0, 2.0, 5.0), TOL);
    assert!((above.v - 2.0).abs() <= 1e-9);
    assert!((above.distance - (1.0f64 + 9.0).sqrt()).abs() <= 1e-9);
    // Inside: the basis's projection.
    let inside = patch.project_point(Point::new(0.0, 2.0, 1.0), TOL);
    assert!((inside.u - 0.5 * PI).abs() <= 1e-12);
    assert!((inside.distance - 1.0).abs() <= 1e-12);
}

#[test]
fn test_holds_accepts_a_point_within_confusion_past_an_end() {
    let patch = cylinder().trimmed((0.0, PI), (0.0, 2.0)).unwrap();
    let restriction = patch.restriction();
    assert!(restriction.holds((PI + 0.5 * TOL.confusion, 1.0), TOL));
    assert!(!restriction.holds((PI + 1e-3, 1.0), TOL));
    assert!(restriction.holds((0.5 * PI + TAU, 1.0), TOL));
}

#[test]
fn test_the_bounding_box_holds_the_patch_only() {
    let patch = cylinder().trimmed((0.0, PI), (0.0, 2.0)).unwrap();
    let bounds = patch.bounding_box().unwrap();
    assert!(
        bounds.min_corner().y >= -1e-12,
        "the patch is the half y >= 0"
    );
    for i in 0..=8 {
        for j in 0..=8 {
            let point = patch.point_at(PI * f64::from(i) / 8.0, 2.0 * f64::from(j) / 8.0);
            assert!(bounds.enlarged(1e-12).encloses(point));
        }
    }
}

#[test]
fn test_a_patch_over_a_whole_turn_is_closed() {
    let around = cylinder().trimmed((0.5, 0.5 + TAU), (0.0, 1.0)).unwrap();
    assert!(around.is_u_closed(TOL) && !around.is_v_closed(TOL));
    let half = cylinder().trimmed((0.0, PI), (0.0, 1.0)).unwrap();
    assert!(!half.is_u_closed(TOL));
}

/// A tube of square section, a crease along each of its four edges:
/// closed in `u` without a period.
fn square_tube() -> BSplineSurface {
    let corners = [
        (1.0, 1.0),
        (-1.0, 1.0),
        (-1.0, -1.0),
        (1.0, -1.0),
        (1.0, 1.0),
    ];
    BSplineSurface::new(
        1,
        1,
        corners
            .iter()
            .map(|&(x, y)| vec![Point::new(x, y, 0.0), Point::new(x, y, 2.0)])
            .collect(),
        vec![0.0, 1.0, 2.0, 3.0, 4.0],
        vec![2, 1, 1, 1, 2],
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap()
}

#[test]
fn test_a_patch_of_a_closed_spline_is_closed_only_over_its_bounds() {
    let tube = square_tube();
    assert!(tube.is_u_closed(TOL) && !tube.is_u_periodic());
    let whole = tube.clone().trimmed((0.0, 4.0), (0.0, 0.5)).unwrap();
    assert!(whole.is_u_closed(TOL) && !whole.is_v_closed(TOL));
    let part = tube.trimmed((0.0, 3.0), (0.0, 0.5)).unwrap();
    assert!(!part.is_u_closed(TOL));
}

#[test]
fn test_a_patch_that_avoids_a_crease_is_smooth() {
    let face = square_tube().trimmed((1.0, 2.0), (0.0, 1.0)).unwrap();
    assert_eq!(face.min_continuity_u(), Continuity::Smooth);
    assert_eq!(face.continuity_u(1.0, TOL), Continuity::Smooth);
    let two_faces = square_tube().trimmed((1.0, 3.0), (0.0, 1.0)).unwrap();
    assert_eq!(two_faces.min_continuity_u(), Continuity::Order(0));
    assert_eq!(two_faces.continuity_u(2.0, TOL), Continuity::Order(0));
}
