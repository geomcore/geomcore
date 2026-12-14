//! Tests of the offsets of surfaces: the elementary surfaces offset to
//! their own type with `offset(u, v) = S(u, v) + d N(u, v)` at the same
//! parameters, and the other surfaces to an offset surface.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::*;
use crate::prelude::*;
use crate::{Axis, Circle, Point};

const TOL: Tolerance = Tolerance::DEFAULT;

/// A frame with no axis along a coordinate axis.
fn tilted() -> Frame {
    Frame::new(
        Point::new(1.0, -2.0, 0.5),
        Vector::new(0.3, -0.4, 1.0),
        Vector::new(1.0, 0.2, 0.0),
    )
    .unwrap()
}

/// `count + 1` evenly spaced values over `(first, last)`.
fn spaced((first, last): (f64, f64), count: usize) -> impl Iterator<Item = f64> + Clone {
    (0..=count).map(move |k| first + (last - first) * (k as f64 / count as f64))
}

/// Checks `offset.point_at(u, v) == surface.point_at(u, v) + d N(u, v)`
/// on a grid of `us` by `vs`, `N` the surface's own unit normal.
fn assert_offset_points(
    surface: &impl ParametricSurface,
    offset: &impl ParametricSurface,
    distance: f64,
    us: (f64, f64),
    vs: (f64, f64),
) {
    for u in spaced(us, 7) {
        for v in spaced(vs, 7) {
            let normal = surface.normal(u, v, TOL).unwrap();
            let expected = surface.point_at(u, v) + distance * normal;
            let got = offset.point_at(u, v);
            assert!(
                got.distance(expected) < 1e-12,
                "at ({u}, {v}): {got:?} != {expected:?}"
            );
        }
    }
}

/// The four orientations of a surface: as built, and reversed in `u`, in
/// `v` and in both, which turn the normal over or keep it.
fn orientations<S: ReversibleSurface + Clone>(surface: S) -> [S; 4] {
    [
        surface.clone(),
        surface.reversed_u(),
        surface.reversed_v(),
        surface.reversed_u().reversed_v(),
    ]
}

const DISTANCES: [f64; 4] = [0.75, -0.75, 3.5, -0.2];

/// The offset, or `None` when it is refused for a radius at or below
/// zero: the distances run past the radius in one orientation of each
/// sample.
fn offset_or_refused<S>(offset: Result<S, SurfaceOffsetError>) -> Option<S> {
    match offset {
        Ok(offset) => Some(offset),
        Err(SurfaceOffsetError::NonPositiveRadius { radius }) => {
            assert!(radius <= 0.0, "{radius}");
            None
        }
        Err(error) => panic!("{error}"),
    }
}

#[test]
fn test_plane_moves_along_its_normal() {
    for plane in orientations(Plane::from_frame(tilted())) {
        for distance in DISTANCES {
            let offset = plane.offset(distance, TOL).unwrap();
            assert_offset_points(&plane, &offset, distance, (-3.0, 3.0), (-3.0, 3.0));
            assert_eq!(offset.axis().direction(), plane.axis().direction());
        }
    }
}

#[test]
fn test_cylinder_changes_its_radius() {
    let cylinder = Cylinder::from_frame(tilted(), 2.0).unwrap();
    assert_eq!(cylinder.offset(0.75, TOL).unwrap().radius(), 2.75);
    for cylinder in orientations(cylinder) {
        for distance in [0.75, -0.75, 3.5, -1.9] {
            let Some(offset) = offset_or_refused(cylinder.offset(distance, TOL)) else {
                continue;
            };
            assert_offset_points(&cylinder, &offset, distance, (0.0, TAU), (-3.0, 3.0));
            assert_eq!(offset.frame(), cylinder.frame());
        }
    }
}

#[test]
fn test_sphere_changes_its_radius() {
    let sphere = Sphere::from_frame(tilted(), 2.0).unwrap();
    for sphere in orientations(sphere) {
        for distance in [0.75, -0.75, 3.5, -1.9] {
            let Some(offset) = offset_or_refused(sphere.offset(distance, TOL)) else {
                continue;
            };
            assert_offset_points(&sphere, &offset, distance, (0.0, TAU), (-1.5, 1.5));
        }
    }
}

#[test]
fn test_torus_changes_its_minor_radius() {
    let torus = Torus::from_frame(tilted(), 5.0, 1.5).unwrap();
    for torus in orientations(torus) {
        // Past the major radius the tube crosses the axis, still in the
        // same parameters.
        for distance in [0.75, -0.75, 4.0, -1.4] {
            let Some(offset) = offset_or_refused(torus.offset(distance, TOL)) else {
                continue;
            };
            assert_eq!(offset.major_radius(), 5.0);
            assert_offset_points(&torus, &offset, distance, (0.0, TAU), (0.0, TAU));
        }
    }
}

#[test]
fn test_cone_moves_its_apex_on_the_nappe_of_its_reference_circle() {
    let cone = Cone::from_frame(tilted(), 0.4, 2.0).unwrap();
    for cone in orientations(cone) {
        // The nappe of the reference circle: where `R + v sin(a) > 0`.
        let apex = -cone.reference_radius() / cone.half_angle().sin();
        let nappe = if apex < 0.0 {
            (apex + 0.5, apex + 8.0)
        } else {
            (apex - 8.0, apex - 0.5)
        };
        // 3.5 carries the reference circle across the axis on the cones
        // whose normal points to it.
        for distance in [0.75, -0.75, 3.5, -3.5] {
            let offset = cone.offset(distance, TOL).unwrap();
            assert_eq!(offset.half_angle().abs(), 0.4);
            assert!(offset.reference_radius() >= 0.0);
            assert_offset_points(&cone, &offset, distance, (0.0, TAU), nappe);
        }
    }
}

#[test]
fn test_cone_offset_crossing_the_axis_keeps_the_half_angle_magnitude_and_the_axis() {
    let cone = Cone::from_frame(Frame::WORLD, 0.4, 1.0).unwrap();
    let offset = cone.offset(-2.0, TOL).unwrap();
    assert!((offset.reference_radius() - (2.0 * 0.4f64.cos() - 1.0)).abs() < 1e-15);
    assert_eq!(offset.half_angle(), -0.4);
    assert!(offset.axis().is_coaxial(cone.axis(), TOL));
}

#[test]
fn test_radius_at_or_below_confusion_is_refused() {
    let cylinder = Cylinder::from_frame(tilted(), 2.0).unwrap();
    assert_eq!(
        cylinder.offset(-2.0, TOL),
        Err(SurfaceOffsetError::NonPositiveRadius { radius: 0.0 })
    );
    assert_eq!(
        cylinder.offset(-3.0, TOL),
        Err(SurfaceOffsetError::NonPositiveRadius { radius: -1.0 })
    );
    // Reversed, the normal points to the axis: a positive distance shrinks.
    assert_eq!(
        cylinder.reversed_u().offset(2.5, TOL),
        Err(SurfaceOffsetError::NonPositiveRadius { radius: -0.5 })
    );
    let sphere = Sphere::from_frame(tilted(), 1.0).unwrap();
    assert!(matches!(
        sphere.offset(-1.0 + 1e-9, TOL),
        Err(SurfaceOffsetError::NonPositiveRadius { .. })
    ));
    let torus = Torus::from_frame(tilted(), 5.0, 1.5).unwrap();
    assert_eq!(
        torus.offset(-1.5, TOL),
        Err(SurfaceOffsetError::NonPositiveRadius { radius: 0.0 })
    );
}

#[test]
fn test_non_finite_distance_is_refused() {
    let plane = Plane::from_frame(tilted());
    let cone = Cone::from_frame(tilted(), 0.4, 2.0).unwrap();
    for distance in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            plane.offset(distance, TOL),
            Err(SurfaceOffsetError::InvalidDistance)
        );
        assert_eq!(
            cone.offset(distance, TOL),
            Err(SurfaceOffsetError::InvalidDistance)
        );
        let surface = Surface::from(cone);
        assert_eq!(
            surface.offset(distance, TOL),
            Err(SurfaceOffsetError::InvalidDistance)
        );
    }
}

/// The surfaces whose offsets the composition tests run on.
fn elementary_samples() -> Vec<ElementarySurface> {
    let frame = tilted();
    vec![
        Plane::from_frame(frame).into(),
        Cylinder::from_frame(frame, 2.0).unwrap().into(),
        Cone::from_frame(frame, 0.4, 2.0).unwrap().into(),
        Sphere::from_frame(frame, 2.0).unwrap().into(),
        Torus::from_frame(frame, 5.0, 1.5).unwrap().into(),
    ]
}

#[test]
fn test_offset_of_an_offset_is_the_offset_by_the_sum() {
    for surface in elementary_samples() {
        for surface in orientations(surface) {
            let twice = surface.offset(0.5, TOL).unwrap().offset(-0.2, TOL).unwrap();
            let once = surface.offset(0.3, TOL).unwrap();
            for (u, v) in [(0.3, 0.4), (2.0, -0.7), (4.0, 1.1)] {
                assert!(
                    twice.point_at(u, v).distance(once.point_at(u, v)) < 1e-12,
                    "{surface:?}"
                );
            }
        }
    }
}

#[test]
fn test_elementary_surfaces_offset_through_the_enums_to_their_own_variant() {
    for surface in elementary_samples() {
        let offset = surface.offset(0.5, TOL).unwrap();
        assert_eq!(
            std::mem::discriminant(&Surface::from(offset)),
            std::mem::discriminant(&Surface::from(surface))
        );
        assert_eq!(
            Surface::from(surface).offset(0.5, TOL),
            Ok(Surface::from(offset))
        );
    }
}

#[test]
fn test_other_surfaces_offset_to_an_offset_surface() {
    let circle = Circle::from_frame(tilted(), 2.0).unwrap();
    let extrusion = ExtrusionSurface::new(circle.into(), Vector::new(0.1, 0.2, 1.0)).unwrap();
    let offset = extrusion.offset(0.5, TOL).unwrap();
    assert_eq!(offset.basis(), &Surface::from(extrusion.clone()));
    assert_eq!(offset.distance(), 0.5);
    let again = offset.offset(0.25, TOL).unwrap();
    assert_eq!(again.basis(), &Surface::from(extrusion.clone()));
    assert_eq!(again.distance(), 0.75);
    assert_eq!(
        Surface::from(extrusion).offset(0.5, TOL),
        Ok(Surface::Offset(offset))
    );
    let axis = Axis::new(Point::ORIGIN, Vector::Z).unwrap();
    let revolution = RevolutionSurface::new(
        Circle::from_frame(
            Frame::new(Point::new(3.0, 0.0, 0.0), Vector::Y, Vector::X).unwrap(),
            1.0,
        )
        .unwrap()
        .into(),
        axis,
    )
    .unwrap();
    assert!(revolution.offset(f64::NAN, TOL).is_err());
    let offset = revolution.offset(0.5, TOL).unwrap();
    // The revolution of a circle is a torus: its offset is the torus's
    // outer or inner one, whichever side the revolution's normal is on.
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let sides = [0.5, -0.5].map(|distance| torus.offset(distance, TOL).unwrap());
    let side = sides
        .iter()
        .position(|side| side.contains(offset.point_at(0.0, 0.0), TOL))
        .expect("the offset lies on one of the torus's offsets");
    for (u, v) in [(1.0, FRAC_PI_2), (PI, 2.5), (5.0, 4.0)] {
        let point = offset.point_at(u, v);
        assert!(sides[side].contains(point, TOL), "{point:?}");
    }
}
