//! A torus against a cylinder, a cone or a second torus off its axis.

use super::*;
use crate::{
    Axis, Frame, IntersectionMethod, OcticCurve, Torus, TorusConeIntersection,
    TorusCylinderIntersection, TorusTorusIntersection, Transform, Transformable,
};

/// The torus of radii 4 and 1 about `Z` through the origin.
fn torus() -> Torus {
    Torus::new(Point::ORIGIN, Vector::Z, 4.0, 1.0).unwrap()
}

/// The points of each loop of `curve` lie within `within` of both
/// surfaces, and each loop closes.
fn assert_on_both<A: ParametricSurface, B: ParametricSurface>(
    curve: &OcticCurve,
    first: &A,
    second: &B,
    within: f64,
) {
    for component in 0..curve.component_count() {
        for k in 0..=512 {
            let p = curve.point_at(component, k as f64 * TAU / 512.0);
            assert!(
                off(first, p) < within && off(second, p) < within,
                "loop {component} at {k}: {p:?} off by {} and {}",
                off(first, p),
                off(second, p)
            );
        }
        let (start, end) = (
            curve.point_at(component, 0.0),
            curve.point_at(component, TAU),
        );
        assert!(start.distance(end) < 1e-12);
    }
    for p in curve.contact_points() {
        assert!(off(first, *p) < within && off(second, *p) < within);
    }
}

/// The curve of the torus and `cylinder`, its exact points within `within`
/// of both.
fn cylinder_octic(torus: &Torus, cylinder: &Cylinder, within: f64) -> OcticCurve {
    let result = torus.intersect_exact(cylinder, TOL);
    let TorusCylinderIntersection::Octic(curve) = result else {
        panic!("expected the octic, got {result:?}");
    };
    assert_on_both(&curve, torus, cylinder, within);
    *curve
}

/// The curve of the torus and `cone`, its exact points within `within` of
/// both.
fn cone_octic(torus: &Torus, cone: &Cone, within: f64) -> OcticCurve {
    let result = torus.intersect_exact(cone, TOL);
    let TorusConeIntersection::Octic(curve) = result else {
        panic!("expected the octic, got {result:?}");
    };
    assert_on_both(&curve, torus, cone, within);
    *curve
}

/// The routed pair is exact and complete in both orders, with `count`
/// fitted loops, curves in both surfaces' parameters, as many loops as
/// the marcher traces, and `contacts` points where the surfaces touch.
fn assert_routed_on_both<A, B>(first: &A, second: &B, count: usize, contacts: usize)
where
    A: ParametricSurface + Intersect<B, Output = SurfaceSurfaceIntersection>,
    B: ParametricSurface + Intersect<A, Output = SurfaceSurfaceIntersection>,
{
    assert_routed_both_ways(first, second, count, contacts);
    for piece in first.intersect(second, TOL).curves() {
        assert!(piece.first_uv_curve.is_some() && piece.second_uv_curve.is_some());
    }
}

#[test]
fn test_a_thin_cylinder_through_the_tube_meets_it_in_two_loops() {
    let torus = torus();
    let pipe = Cylinder::new(Point::new(4.0, 0.0, 0.0), Vector::Z, 0.5).unwrap();
    assert_eq!(cylinder_octic(&torus, &pipe, 1e-12).component_count(), 2);
    assert_routed_on_both(&torus, &pipe, 2, 0);
    // Off the tube's centre and tilted.
    let pipe = Cylinder::new(Point::new(3.7, 0.4, 0.0), Vector::new(0.3, 0.2, 1.0), 0.4).unwrap();
    assert_eq!(cylinder_octic(&torus, &pipe, 1e-12).component_count(), 2);
    assert_routed_on_both(&torus, &pipe, 2, 0);
}

#[test]
fn test_a_cylinder_along_a_diameter_meets_the_torus_in_four_loops() {
    let torus = torus();
    let pipe = Cylinder::new(Point::ORIGIN, Vector::X, 0.5).unwrap();
    assert_eq!(cylinder_octic(&torus, &pipe, 1e-12).component_count(), 4);
    assert_routed_on_both(&torus, &pipe, 4, 0);
}

#[test]
fn test_a_cylinder_touching_the_outer_equator_meets_the_torus_at_a_point() {
    let torus = torus();
    // Touching, or apart within confusion: the point.
    for gap in [0.0, 0.5e-7] {
        let pipe = Cylinder::new(Point::new(5.5 + gap, 0.0, 0.0), Vector::Z, 0.5).unwrap();
        let result = torus.intersect_exact(&pipe, TOL);
        let TorusCylinderIntersection::TangentPoint(point) = result else {
            panic!("expected the point, got {result:?}");
        };
        assert!(point.distance(Point::new(5.0, 0.0, 0.0)) < 1e-6);
    }
    // Through by half a confusion: a loop `√(2 · 0.5e-7 / 2.2)`, about
    // `2e-4`, around the point, beyond confusion of it (ADR 0057).
    let pipe = Cylinder::new(Point::new(5.5 - 0.5e-7, 0.0, 0.0), Vector::Z, 0.5).unwrap();
    let curve = cylinder_octic(&torus, &pipe, 1e-12);
    assert_eq!(curve.component_count(), 1);
    assert!(curve.contact_points().is_empty());
    let pipe = Cylinder::new(Point::new(5.6, 0.0, 0.0), Vector::Z, 0.5).unwrap();
    assert_eq!(
        torus.intersect_exact(&pipe, TOL),
        TorusCylinderIntersection::Empty
    );
}

#[test]
fn test_a_cone_through_the_tube_meets_it_in_two_loops() {
    let torus = torus();
    let frame = Frame::from_z(Point::new(4.0, 0.0, 0.0), Vector::new(0.1, 0.0, 1.0)).unwrap();
    let cone = Cone::from_frame(frame, 0.15, 0.4).unwrap();
    assert_eq!(cone_octic(&torus, &cone, 1e-12).component_count(), 2);
    assert_routed_on_both(&torus, &cone, 2, 0);
}

#[test]
fn test_a_cone_with_its_apex_on_the_torus_crosses_itself_there() {
    let torus = torus();
    // Along the axis at the outer equator: the tangent plane holds the
    // axis, so it cuts the cone in two lines through the apex.
    let apex = Point::new(5.0, 0.0, 0.0);
    let frame = Frame::from_z(apex, Vector::Z).unwrap();
    let cone = Cone::from_frame(frame, 0.3, 0.0).unwrap();
    assert!(cone.apex().distance(apex) < 1e-15);
    // Near the apex, a point's distance to the cone is read off a
    // projection there, good to about `1e-12`.
    let curve = cone_octic(&torus, &cone, 1e-10);
    assert_eq!(curve.contact_points().len(), 1);
    assert!(curve.contact_points()[0].distance(apex) < 1e-12);
    // The loop through the apex twice: the marcher splits it there.
    assert_eq!(curve.component_count(), 1);
    let torus_first = torus.intersect(&cone, TOL);
    let cone_first = cone.intersect(&torus, TOL);
    assert_routed_result(&torus_first, &torus, &cone, 1, 1);
    assert_routed_result(&cone_first, &cone, &torus, 1, 1);
    // The cone's parameters fail at its apex, so the loop has a curve in
    // the torus's parameters only.
    let (on_torus, on_cone) = (&torus_first.curves()[0], &cone_first.curves()[0]);
    assert!(on_torus.first_uv_curve.is_some() && on_torus.second_uv_curve.is_none());
    assert!(on_cone.first_uv_curve.is_none() && on_cone.second_uv_curve.is_some());
}

/// Cylinders through the torus at assorted places, directions and radii.
fn cylinders_anywhere() -> impl Iterator<Item = Cylinder> {
    (0..24).map(|k| {
        let t = k as f64;
        let origin = Point::new(
            3.0 * (0.7 * t).cos(),
            2.5 * (1.3 * t).sin(),
            0.8 * (0.4 * t).cos(),
        );
        let direction = Vector::new((0.9 * t).sin(), (0.5 * t).cos(), 1.0 + 0.3 * t.cos());
        Cylinder::new(origin, direction, 0.3 + 0.12 * (k % 9) as f64).unwrap()
    })
}

/// Cones through the torus at assorted places, directions and angles.
fn cones_anywhere() -> impl Iterator<Item = Cone> {
    (0..24).map(|k| {
        let t = k as f64;
        let origin = Point::new(
            3.0 * (0.7 * t).cos(),
            2.5 * (1.3 * t).sin(),
            1.5 + 0.8 * (0.4 * t).cos(),
        );
        let direction = Vector::new((0.9 * t).sin(), (0.5 * t).cos(), 1.0 + 0.3 * t.cos());
        let frame = Frame::from_z(origin, direction).unwrap();
        Cone::from_frame(
            frame,
            0.1 + 0.05 * (k % 7) as f64,
            0.3 + 0.1 * (k % 5) as f64,
        )
        .unwrap()
    })
}

#[test]
fn test_cylinders_anywhere_cut_the_loops_the_marcher_traces() {
    let torus = torus();
    let mut cut = 0;
    for pipe in cylinders_anywhere() {
        match torus.intersect_exact(&pipe, TOL) {
            TorusCylinderIntersection::Octic(curve) => {
                assert_on_both(&curve, &torus, &pipe, 1e-12);
                assert!(curve.contact_points().is_empty());
                assert_routed_on_both(&torus, &pipe, curve.component_count(), 0);
                cut += 1;
            }
            TorusCylinderIntersection::Empty => assert_routed_on_both(&torus, &pipe, 0, 0),
            other => panic!("{pipe:?}: {other:?}"),
        }
    }
    assert!(cut >= 18);
}

#[test]
fn test_cones_anywhere_cut_the_loops_the_marcher_traces() {
    let torus = torus();
    let mut cut = 0;
    for cone in cones_anywhere() {
        match torus.intersect_exact(&cone, TOL) {
            TorusConeIntersection::Octic(curve) => {
                assert_on_both(&curve, &torus, &cone, 1e-12);
                assert!(curve.contact_points().is_empty());
                assert_routed_on_both(&torus, &cone, curve.component_count(), 0);
                cut += 1;
            }
            TorusConeIntersection::Empty => assert_routed_on_both(&torus, &cone, 0, 0),
            other => panic!("{cone:?}: {other:?}"),
        }
    }
    assert!(cut >= 18);
}

#[test]
fn test_a_cylinder_touching_both_equators_crosses_itself_at_both() {
    // Radius 4 about (−1, 0): it touches the inner equator at (3, 0, 0)
    // and the outer one at (−5, 0, 0), bending less than the torus across
    // the tube at both, so the curve crosses itself there: a loop above
    // and one below, crossing at both points. The marcher splits them at
    // the crossings.
    let torus = torus();
    let wide = Cylinder::new(Point::new(-1.0, 0.0, 0.0), Vector::Z, 4.0).unwrap();
    let curve = cylinder_octic(&torus, &wide, 1e-12);
    assert_eq!(curve.component_count(), 2);
    let contacts = curve.contact_points();
    assert_eq!(contacts.len(), 2);
    for expected in [Point::new(3.0, 0.0, 0.0), Point::new(-5.0, 0.0, 0.0)] {
        assert!(
            contacts.iter().any(|p| p.distance(expected) < 1e-6),
            "{contacts:?}"
        );
    }
    assert_routed_result(&torus.intersect(&wide, TOL), &torus, &wide, 2, 2);
    assert_routed_result(&wide.intersect(&torus, TOL), &wide, &torus, 2, 2);
    // Wider or narrower by half a confusion, the loops part at one point
    // and join at the other, `√(2 · 0.5e-7)` or more from each, beyond
    // confusion of them (ADR 0057): one loop, crossing nowhere.
    for gap in [0.5e-7, -0.5e-7] {
        let wide = Cylinder::new(Point::new(-1.0, 0.0, 0.0), Vector::Z, 4.0 + gap).unwrap();
        let curve = cylinder_octic(&torus, &wide, 1e-12);
        assert_eq!(curve.component_count(), 1);
        assert!(curve.contact_points().is_empty());
    }
}

#[test]
fn test_a_cylinder_touching_both_equators_within_rounding_crosses_itself_at_both() {
    let torus = torus();
    for gap in [1e-15, -1e-15] {
        let wide = Cylinder::new(Point::new(-1.0, 0.0, 0.0), Vector::Z, 4.0 + gap).unwrap();
        // On the cylinder widened by the gap to touch exactly.
        let curve = cylinder_octic(&torus, &wide, gap.abs() + 1e-12);
        assert_eq!(curve.component_count(), 2);
        let contacts = curve.contact_points();
        assert_eq!(contacts.len(), 2);
        for expected in [Point::new(3.0, 0.0, 0.0), Point::new(-5.0, 0.0, 0.0)] {
            assert!(
                contacts.iter().any(|p| p.distance(expected) < 1e-6),
                "{contacts:?}"
            );
        }
        assert_routed_result(&torus.intersect(&wide, TOL), &torus, &wide, 2, 2);
        assert_routed_result(&wide.intersect(&torus, TOL), &wide, &torus, 2, 2);
    }
}

#[test]
fn test_a_cylinder_holding_a_tube_circle_or_a_horn_torus_is_not_read_in_closed_form() {
    // Along the centre circle's tangent at (4, 0, 0), of the tube's radius:
    // it holds the tube circle there, which the curve splits off.
    let torus = torus();
    let holding = Cylinder::new(Point::new(4.0, 0.0, 0.0), Vector::Y, 1.0).unwrap();
    assert_eq!(
        torus.intersect_exact(&holding, TOL),
        TorusCylinderIntersection::NotAnalytic
    );
    let horn = Torus::new(Point::ORIGIN, Vector::Z, 1.0, 1.0).unwrap();
    let pipe = Cylinder::new(Point::new(1.0, 0.0, 0.0), Vector::Z, 0.3).unwrap();
    assert_eq!(
        horn.intersect_exact(&pipe, TOL),
        TorusCylinderIntersection::NotAnalytic
    );
}

/// The curve of the two tori, its exact points within `within` of both.
fn torus_octic(first: &Torus, second: &Torus, within: f64) -> OcticCurve {
    let result = first.intersect_exact(second, TOL);
    let TorusTorusIntersection::Octic(curve) = result else {
        panic!("expected the octic, got {result:?}");
    };
    assert_on_both(&curve, first, second, within);
    *curve
}

#[test]
fn test_two_equal_tori_linked_like_a_chain_meet_in_two_loops() {
    // Each tube passes through the other's hole and their tubes overlap on
    // both sides.
    let first = Torus::new(Point::ORIGIN, Vector::Z, 4.0, 1.7).unwrap();
    let second = Torus::new(Point::new(3.2, 0.0, 0.0), Vector::Y, 4.0, 1.7).unwrap();
    assert_eq!(torus_octic(&first, &second, 1e-12).component_count(), 2);
    assert_routed_on_both(&first, &second, 2, 0);
}

#[test]
fn test_two_tori_side_by_side_cross_where_they_touch() {
    // Equal and in one plane: the plane halfway between them holds a whole
    // section of both, and the rest of the curve crosses it at four points
    // where the tori touch. The marcher splits the loops there.
    let torus = torus();
    let beside = Torus::new(Point::new(7.0, 0.0, 0.0), Vector::Z, 4.0, 1.0).unwrap();
    let curve = torus_octic(&torus, &beside, 1e-12);
    assert_eq!(curve.component_count(), 3);
    assert_eq!(curve.contact_points().len(), 4);
    for point in curve.contact_points() {
        assert!((point.x - 3.5).abs() < 1e-9, "{point:?}");
    }
    assert_routed_result(&torus.intersect(&beside, TOL), &torus, &beside, 3, 4);
    assert_routed_result(&beside.intersect(&torus, TOL), &beside, &torus, 3, 4);
    // Tilted, they cross in one loop.
    let tilted = Torus::new(
        Point::new(7.0, 0.0, 0.3),
        Vector::new(0.2, 0.1, 1.0),
        4.0,
        1.0,
    )
    .unwrap();
    assert_eq!(torus_octic(&torus, &tilted, 1e-12).component_count(), 1);
    assert_routed_on_both(&torus, &tilted, 1, 0);
}

#[test]
fn test_two_tori_touching_at_a_point_meet_there_only() {
    // Outer equators touching at (5, 0, 0), the second standing across the
    // first, or apart within confusion.
    let torus = torus();
    // Through by half a confusion: a loop `√(2 · 0.5e-7 / 1.2)`, about
    // `3e-4`, around the point, beyond confusion of it (ADR 0057).
    let through = Torus::new(Point::new(10.0 - 0.5e-7, 0.0, 0.0), Vector::Y, 4.0, 1.0).unwrap();
    assert_eq!(torus_octic(&torus, &through, 1e-12).component_count(), 1);
    for gap in [0.0, 0.5e-7] {
        let standing = Torus::new(Point::new(10.0 + gap, 0.0, 0.0), Vector::Y, 4.0, 1.0).unwrap();
        let result = torus.intersect_exact(&standing, TOL);
        let TorusTorusIntersection::TangentPoint(point) = result else {
            panic!("expected the point, got {result:?}");
        };
        assert!(point.distance(Point::new(5.0, 0.0, 0.0)) < 1e-6);
        assert_routed_result(&torus.intersect(&standing, TOL), &torus, &standing, 0, 1);
    }
    let apart = Torus::new(Point::new(10.1, 0.0, 0.0), Vector::Y, 4.0, 1.0).unwrap();
    assert_eq!(
        torus.intersect_exact(&apart, TOL),
        TorusTorusIntersection::Empty
    );
}

#[test]
fn test_pipe_bends_joined_end_to_end_share_their_tube_circle() {
    // Each second torus continues the first's tube at (4, 0, 0): its centre
    // circle touches the first's there and its minor radius is the same.
    // The tori touch all along that tube circle, and the rest of the curve
    // is one loop crossing it.
    let torus = torus();
    let bends = [
        // An S bend in the plane.
        Torus::new(Point::new(8.0, 0.0, 0.0), Vector::Z, 4.0, 1.0).unwrap(),
        // Turning up, and turning back inside.
        Torus::new(Point::new(4.0, 0.0, 3.0), Vector::X, 3.0, 1.0).unwrap(),
        Torus::new(Point::new(1.0, 0.0, 0.0), Vector::Z, 3.0, 1.0).unwrap(),
        // Turning off at an angle.
        Torus::new(
            Point::new(4.0 + 3.0 * 0.8, 0.0, 3.0 * 0.6),
            Vector::new(0.8, 0.0, 0.6).cross(Vector::Y),
            3.0,
            1.0,
        )
        .unwrap(),
    ];
    for bend in &bends {
        let curve = torus_octic(&torus, bend, 1e-12);
        assert_eq!(curve.component_count(), 1, "{bend:?}");
        let circle = curve.shared_circle().expect("the shared tube circle");
        assert!(circle.center().distance(Point::new(4.0, 0.0, 0.0)) < 1e-12);
        assert!((circle.radius() - 1.0).abs() < 1e-12);
        for (first, second) in [(&torus, bend), (bend, &torus)] {
            let result = first.intersect(second, TOL);
            assert_eq!(result.method(), IntersectionMethod::Exact);
            let curves = result.curves();
            assert_eq!(curves.len(), 2, "{bend:?}");
            assert_eq!(curves.iter().filter(|c| c.tangent).count(), 1);
            for piece in curves.iter().filter(|c| !c.tangent) {
                assert!(piece.first_uv_curve.is_some() && piece.second_uv_curve.is_some());
            }
        }
    }
    // Turning back inside, the inner equator of the first touches the outer
    // equator of the second at (−3, 0, 0), where the loop crosses itself.
    let inside = torus_octic(&torus, &bends[2], 1e-12);
    assert_eq!(inside.contact_points().len(), 1);
    assert!(inside.contact_points()[0].distance(Point::new(-3.0, 0.0, 0.0)) < 1e-9);
}

#[test]
fn test_tori_anywhere_cut_the_loops_the_marcher_traces() {
    let torus = torus();
    let mut cut = 0;
    for k in 0..24 {
        let t = k as f64;
        let centre = Point::new(
            5.0 * (0.7 * t).cos(),
            4.0 * (1.3 * t).sin(),
            1.5 * (0.4 * t).cos(),
        );
        let axis = Vector::new((0.9 * t).sin(), (0.5 * t).cos(), 0.5 + 0.3 * t.cos());
        let other = Torus::new(
            centre,
            axis,
            2.0 + 0.4 * (k % 6) as f64,
            0.4 + 0.15 * (k % 5) as f64,
        )
        .unwrap();
        match torus.intersect_exact(&other, TOL) {
            TorusTorusIntersection::Octic(curve) => {
                assert_on_both(&curve, &torus, &other, 1e-12);
                assert!(curve.contact_points().is_empty());
                assert_routed_on_both(&torus, &other, curve.component_count(), 0);
                cut += 1;
            }
            TorusTorusIntersection::Empty => assert_routed_on_both(&torus, &other, 0, 0),
            result => panic!("{other:?}: {result:?}"),
        }
    }
    assert!(cut >= 18);
}

/// The routed curves of `first` and `second` in both orders: exact,
/// complete, fitted within confusion of both tori with their curves in
/// both tori's parameters, as many in either order, and one of them on
/// the circle of `centre`, `normal` and `radius` they share. The count of
/// curves and of contact points is returned.
fn assert_shared_circle_read_both_ways(
    first: &Torus,
    second: &Torus,
    (centre, normal, radius): (Point, Vector, f64),
) -> (usize, usize) {
    let mut counts = Vec::new();
    for (one, other) in [(first, second), (second, first)] {
        let exact = one.intersect_exact(other, TOL);
        let TorusTorusIntersection::Octic(curve) = exact else {
            panic!("expected the octic, got {exact:?}");
        };
        assert_on_both(&curve, one, other, 1e-9);
        let result = one.intersect(other, TOL);
        let (count, contacts) = (result.curves().len(), result.contact_points().len());
        assert_routed_result(&result, one, other, count, contacts);
        for piece in result.curves() {
            assert!(piece.first_uv_curve.is_some() && piece.second_uv_curve.is_some());
        }
        let off_the_circle = |p: Point| {
            let w = p - centre;
            let height = w.dot(normal);
            ((w - normal * height).magnitude() - radius).hypot(height)
        };
        let on_the_circle = result.curves().iter().filter(|piece| {
            let (t0, t1) = piece.curve.bounds();
            (0..=200).all(|k| {
                let p = piece.curve.point_at(t0 + (t1 - t0) * k as f64 / 200.0);
                off_the_circle(p) <= TOL.confusion
            })
        });
        assert_eq!(on_the_circle.count(), 1, "{one:?} against {other:?}");
        counts.push((count, contacts));
    }
    assert_eq!(counts[0], counts[1], "{first:?} against {second:?}");
    counts[0]
}

/// The similarities the tori sharing a circle are moved by: none, three
/// turns about axes off the origin, and a translation.
fn placements() -> Vec<Transform> {
    let mut placements = vec![Transform::IDENTITY];
    for k in 0..3 {
        let axis = Axis::new(
            Point::new(0.3, -0.2, 0.1),
            Vector::new(0.3, 1.0, 0.2 * k as f64),
        )
        .unwrap();
        placements.push(Transform::rotation(axis, 0.7 + k as f64));
    }
    placements.push(Transform::translation(Vector::new(120.0, -35.0, 8.0)));
    placements
}

/// A Villarceau circle of [`torus`]: its centre, its unit normal and two
/// unit directions across its plane. The plane through the centre touching
/// the torus at two points cuts it in two such circles, each of the major
/// radius about a point at the minor radius from the centre.
fn villarceau_circle() -> (Point, Vector, [Vector; 2]) {
    let sin: f64 = 0.25;
    let across = Vector::new((1.0 - sin * sin).sqrt(), 0.0, sin);
    (
        Point::new(0.0, 1.0, 0.0),
        Vector::Y.cross(across),
        [Vector::Y, across],
    )
}

#[test]
fn test_a_tube_circle_on_a_latitude_circle_of_the_other_torus_is_read_in_either_order() {
    // The first's tube circle at (4, 0, 0) is a latitude circle of the
    // second, which crosses the first along it. Read along the first's
    // tube circles, `F` vanishes on the line of that circle; along the
    // second's, the circle is a line of roots like any other branch.
    let torus = torus();
    let across = Torus::new(Point::new(4.0, -0.75f64.sqrt(), 0.0), Vector::Y, 1.5, 1.0).unwrap();
    for placement in placements() {
        let first = torus.transformed(placement).unwrap();
        let second = across.transformed(placement).unwrap();
        let circle = (
            placement.apply_point(Point::new(4.0, 0.0, 0.0)),
            placement.apply_vector(Vector::Y),
            1.0,
        );
        assert_eq!(
            assert_shared_circle_read_both_ways(&first, &second, circle),
            (2, 0)
        );
    }
}

#[test]
fn test_a_villarceau_circle_held_by_a_second_torus_is_read_in_either_order() {
    // A tube circle of the second torus is a Villarceau circle of the
    // first: read along the second's tube circles, `F` vanishes on a line,
    // and along the first's the circle is a branch with one point on each
    // tube circle. The tori touch at two points of it, where the rest of
    // the curve crosses it.
    let torus = torus();
    let (centre, normal, [y, across]) = villarceau_circle();
    for major in [5.0, 6.0, 9.0, 12.0] {
        for turn in [0.0, 0.5, 1.2, FRAC_PI_2, 2.0, 3.0] {
            let (sin, cos) = f64::sin_cos(turn);
            let radial = y * cos + across * sin;
            let axis = y * -sin + across * cos;
            let tube = Torus::new(centre - radial * major, axis, major, 4.0).unwrap();
            let (count, contacts) =
                assert_shared_circle_read_both_ways(&torus, &tube, (centre, normal, 4.0));
            assert!(count >= 2 && contacts >= 2, "{tube:?}");
        }
    }
    // A latitude circle of the second torus is the Villarceau circle.
    for (major, minor, height) in [(3.0, 2.0, 1.0), (3.5, 1.0, 0.5), (2.0, 1.5, -1.0)] {
        let angle: f64 = f64::asin(height / minor);
        let scale = 4.0 / (major + minor * angle.cos());
        let tilted = Torus::new(
            centre - normal * (height * scale),
            normal,
            major * scale,
            minor * scale,
        )
        .unwrap();
        for placement in placements() {
            let first = torus.transformed(placement).unwrap();
            let second = tilted.transformed(placement).unwrap();
            let circle = (
                placement.apply_point(centre),
                placement.apply_vector(normal),
                4.0,
            );
            assert_shared_circle_read_both_ways(&first, &second, circle);
        }
    }
}

#[test]
fn test_a_horn_torus_off_the_others_axis_is_not_read_in_closed_form() {
    let horn = Torus::new(Point::new(4.0, 0.0, 0.0), Vector::Y, 1.0, 1.0).unwrap();
    assert_eq!(
        torus().intersect_exact(&horn, TOL),
        TorusTorusIntersection::NotAnalytic
    );
}

#[test]
fn test_a_near_contact_outside_the_cone_keeps_the_torus_loop() {
    let cone = Cone::from_frame(
        Frame::from_axes(
            Point::new(
                -0.11025723068791024,
                0.242628636515349,
                -0.08911219988075893,
            ),
            Vector::new(0.38179461502661605, 0.9081309872860178, 0.17184580840858654),
            Vector::new(
                0.17529755783272788,
                0.11140522404667251,
                -0.9781920272998509,
            ),
            Vector::new(
                -0.907471012294365,
                0.40359259902286776,
                -0.11665922963660974,
            ),
        )
        .unwrap(),
        0.9079020094853771,
        0.0,
    )
    .unwrap();
    let torus = Torus::from_frame(
        Frame::from_axes(
            Point::new(
                -0.10461792558012467,
                0.26321482290096876,
                -0.07252020643933628,
            ),
            Vector::new(
                0.30836472752717825,
                -0.7749043907940427,
                -0.5517557248866591,
            ),
            Vector::new(
                -0.06746838175223359,
                -0.5963763926793814,
                0.7998644983486035,
            ),
            Vector::new(
                -0.9488726006587102,
                -0.20942393221129676,
                -0.2361829890917934,
            ),
        )
        .unwrap(),
        0.01822692280978045,
        0.01373374473310072,
    )
    .unwrap();

    let tol = Tolerance {
        confusion: 1e-9,
        ..Tolerance::DEFAULT
    };
    let result = cone.intersect(&torus, tol);
    assert!(result.is_complete());
    assert_eq!(result.curves().len(), 1);
    assert_eq!(result.contact_points().len(), 1);
    let branch = &result.curves()[0];
    let (low, high) = branch.parameter_range;
    assert!(
        branch
            .curve
            .point_at(low)
            .distance(branch.curve.point_at(high))
            < tol.confusion
    );
    assert!(branch.deviation <= tol.confusion);
    let contact = result.contact_points()[0];
    assert!(off(&cone, contact) <= tol.confusion && off(&torus, contact) <= tol.confusion);
}
