//! Closed forms that answer with the topology of a contact: the curve
//! they stand for must be the one the surfaces as given meet in, whole,
//! and with the points where the surfaces touch.

use std::f64::consts::{FRAC_PI_3, FRAC_PI_6, PI};

use geomcore::*;

const TOL: Tolerance = Tolerance::DEFAULT;

/// `result` is exact and complete, and every curve lies on both surfaces
/// within confusion: over its range, or over `[-3, 3]` where it is
/// unbounded.
fn assert_exact_on_both(
    result: &SurfaceSurfaceIntersection,
    first: &impl ParametricSurface,
    second: &impl ParametricSurface,
    case: &str,
) {
    assert_eq!(result.method(), IntersectionMethod::Exact, "{case}");
    assert!(result.is_complete(), "{case}");
    for piece in result.curves() {
        let (start, end) = piece.curve.bounds();
        let (start, end) = if start.is_finite() {
            (start, end)
        } else {
            (-3.0, 3.0)
        };
        for k in 0..=200 {
            let point = piece
                .curve
                .point_at(start + (end - start) * f64::from(k) / 200.0);
            for distance in [
                first.project_point(point, TOL).distance,
                second.project_point(point, TOL).distance,
            ] {
                assert!(distance <= TOL.confusion, "{case}: {distance:e} off");
            }
        }
    }
}

fn names(result: &SurfaceSurfaceIntersection) -> Vec<&'static str> {
    result
        .curves()
        .iter()
        .map(|piece| match piece.curve {
            Curve::Line(_) => "line",
            Curve::Circle(_) => "circle",
            Curve::Ellipse(_) => "ellipse",
            Curve::Parabola(_) => "parabola",
            Curve::Hyperbola(_) => "hyperbola",
            Curve::BSpline(_) => "loop",
            Curve::QuarticBranch(_) => "branch",
            _ => "other",
        })
        .collect()
}

/// Placements a pair is moved by: none, and a turn with a translation.
fn placements() -> [Transform; 2] {
    let turned = Transform::rotation(
        Axis::new(Point::new(0.3, -1.0, 2.0), Vector::new(1.0, 2.0, 0.5)).unwrap(),
        1.1,
    );
    [
        Transform::IDENTITY,
        turned.then(Transform::translation(Vector::new(4.0, -7.0, 2.5))),
    ]
}

// #561: a pipe elbow and the straight pipe it is joined to.

#[test]
fn test_an_elbow_and_its_straight_pipe_touch_along_the_tube_circle_they_share() {
    for placement in placements() {
        for (major, minor, along) in [(3.0, 1.0, 0.0), (10.0, 2.5, -40.0), (1.0, 0.9, 5.0)] {
            for angle in [0.0f64, 0.7, 4.0] {
                let radial = Vector::new(angle.cos(), angle.sin(), 0.0);
                let tangent = Vector::new(-angle.sin(), angle.cos(), 0.0);
                let centre = Point::ORIGIN + radial * major;
                let elbow = Torus::new(Point::ORIGIN, Vector::Z, major, minor)
                    .unwrap()
                    .transformed(placement)
                    .unwrap();
                let pipe = Cylinder::new(centre + tangent * along, tangent, minor)
                    .unwrap()
                    .transformed(placement)
                    .unwrap();
                let case = format!("radii {major} {minor}, at {angle}");
                for result in [elbow.intersect(&pipe, TOL), pipe.intersect(&elbow, TOL)] {
                    assert_exact_on_both(&result, &elbow, &pipe, &case);
                    assert_eq!(result.contact_points().len(), 0, "{case}");
                    let (tangents, crossing): (Vec<_>, Vec<_>) =
                        result.curves().iter().partition(|piece| piece.tangent);
                    let [shared] = tangents[..] else {
                        panic!("{case}: {} tangent curves", tangents.len());
                    };
                    let Curve::Circle(circle) = shared.curve else {
                        panic!("{case}: the shared circle is a {:?}", shared.curve);
                    };
                    let expected = placement.apply_point(centre);
                    assert!(
                        circle.center().distance(expected) < 1e-12 * (1.0 + major),
                        "{case}"
                    );
                    assert!((circle.radius() - minor).abs() < 1e-14 * major, "{case}");
                    assert_eq!(crossing.len(), 1, "{case}");
                }
            }
        }
    }
}

/// The rest of the curve is `(R + r cos v)(1 + cos u) = 2R`.
#[test]
fn test_the_loop_beside_the_circle_an_elbow_shares_is_the_quotient_in_closed_form() {
    let (major, minor) = (3.0, 1.0);
    let elbow = Torus::new(Point::ORIGIN, Vector::Z, major, minor).unwrap();
    let pipe = Cylinder::new(Point::new(major, 0.0, 0.0), Vector::Y, minor).unwrap();
    let TorusCylinderIntersection::Octic(curve) = elbow.intersect_exact(&pipe, TOL) else {
        panic!("the circle and a loop");
    };
    assert_eq!(curve.component_count(), 1);
    let mut widest: f64 = 0.0;
    for k in 0..=400 {
        let point = curve.point_at(0, f64::from(k) * 2.0 * PI / 400.0);
        let from_axis = point.x.hypot(point.y);
        let cos_u = point.x / from_axis;
        assert!((from_axis * (1.0 + cos_u) - 2.0 * major).abs() < 1e-12);
        widest = widest.max(cos_u.acos());
    }
    // It reaches the outer equator, where `cos u = 2R / (R + r) − 1`.
    assert!((widest - (2.0 * major / (major + minor) - 1.0_f64).acos()).abs() < 1e-3);
}

/// A cone round the same tangent, holding the tube circle, crosses the
/// torus along it: no shared tangent circle.
#[test]
fn test_a_cone_holding_a_tube_circle_crosses_the_torus_there() {
    let elbow = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let cone = Cone::new(Point::new(3.0, 0.0, 0.0), Vector::Y, 0.3, 1.0).unwrap();
    assert_eq!(
        elbow.intersect_exact(&cone, TOL),
        TorusConeIntersection::NotAnalytic
    );
}

// #562: a plane, a parallel cone or a sphere within confusion of a cone's
// apex.

fn upright(half_angle: f64) -> Cone {
    Cone::from_apex(Point::ORIGIN, Vector::Z, half_angle).unwrap()
}

/// The plane at the signed distance `offset` from the origin, its normal
/// at `tilt` from `Z`.
fn plane_past_the_apex(tilt: f64, offset: f64) -> Plane {
    let normal = Vector::new(tilt.sin(), 0.0, tilt.cos());
    Plane::new(Point::ORIGIN + normal * offset, normal).unwrap()
}

#[test]
fn test_a_plane_a_hair_off_a_cones_apex_near_a_generators_tilt_keeps_its_conic() {
    let half_angle = FRAC_PI_6;
    let cone = upright(half_angle);
    for placement in placements() {
        let moved = cone.transformed(placement).unwrap();
        for offset in [9e-8, 5e-8, -5e-8, 1e-9] {
            for turned in [1e-2, 1e-5, 1e-7, 1e-9] {
                for (tilt, expected) in [
                    (FRAC_PI_3 - turned, vec!["ellipse"]),
                    (FRAC_PI_3 + turned, vec!["hyperbola", "hyperbola"]),
                ] {
                    let far = f64::abs(offset / (tilt + half_angle).cos());
                    let plane = plane_past_the_apex(tilt, offset)
                        .transformed(placement)
                        .unwrap();
                    let case = format!("{offset:e} off, tilt {tilt}, {far:e} long");
                    let result = moved.intersect(&plane, TOL);
                    assert_exact_on_both(&result, &moved, &plane, &case);
                    if far <= TOL.confusion {
                        // The conic is within confusion of the apex, or
                        // of the two lines through it.
                        assert_ne!(names(&result), expected, "{case}");
                        continue;
                    }
                    assert_eq!(names(&result), expected, "{case}");
                    let apex = placement.apply_point(Point::ORIGIN);
                    if let Curve::Ellipse(ellipse) = &result.curves()[0].curve {
                        // Its far vertex, from the closed form.
                        let vertex = [0.0, PI]
                            .map(|t| ellipse.point_at(t).distance(apex))
                            .into_iter()
                            .fold(0.0, f64::max);
                        assert!((vertex / far - 1.0).abs() < 1e-5, "{case}: {vertex:e}");
                    }
                }
            }
        }
    }
}

#[test]
fn test_a_plane_through_a_cones_apex_within_rounding_reads_the_apex_or_two_lines() {
    let cone = upright(FRAC_PI_6);
    for offset in [0.0, 1e-17] {
        let short = plane_past_the_apex(FRAC_PI_3 - 1e-9, offset);
        assert!(matches!(
            short.intersect_exact(&cone, TOL),
            PlaneConeIntersection::ApexPoint(_)
        ));
        let past = plane_past_the_apex(FRAC_PI_3 + 1e-9, offset);
        assert!(matches!(
            past.intersect_exact(&cone, TOL),
            PlaneConeIntersection::TwoLines(..)
        ));
    }
}

#[test]
fn test_parallel_cones_whose_common_plane_passes_a_hair_from_an_apex_keep_their_ellipse() {
    let half_angle = FRAC_PI_6;
    let first = upright(half_angle);
    for inside in [1.5e-7, 5e-8, 1e-9] {
        let (sin, cos) = half_angle.sin_cos();
        let apex = Point::new(1.2 * sin - inside * cos, 0.0, 1.2 * cos + inside * sin);
        let second = Cone::from_apex(apex, Vector::Z, half_angle).unwrap();
        let result = first.intersect(&second, TOL);
        let case = format!("{inside:e} inside");
        assert_exact_on_both(&result, &first, &second, &case);
        assert_eq!(names(&result), ["ellipse"], "{case}");
        let Curve::Ellipse(ellipse) = &result.curves()[0].curve else {
            unreachable!()
        };
        // It runs from one apex to the other.
        assert!((ellipse.major_radius() - 0.6).abs() < 1e-3, "{case}");
    }
}

/// The nearest a curve of `result` comes to `point`.
fn approach(result: &SurfaceSurfaceIntersection, point: Point) -> f64 {
    result
        .curves()
        .iter()
        .map(|piece| piece.curve.project_point(point, TOL).distance)
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn test_a_sphere_a_hair_off_a_cones_apex_keeps_the_curve_beside_it() {
    // The centre sees some generators ahead and some behind: `m = C·d(t)`
    // changes sign, and the small root there is `√(2 |C| δ)`.
    let cone = upright(FRAC_PI_6);
    let centre = Point::new(0.8, 0.0, 0.2);
    let reach = centre.distance(Point::ORIGIN);
    for offset in [9e-8, 5e-8, -5e-8, 1e-9, -1e-9, 1e-11, -1e-11] {
        let sphere = Sphere::new(centre, reach + offset).unwrap();
        let result = cone.intersect(&sphere, TOL);
        let case = format!("{offset:e} past the apex");
        assert_exact_on_both(&result, &cone, &sphere, &case);
        assert!(result.contact_points().is_empty(), "{case}");
        // On the generator with `m² = 2 |C| δ`, the roots merge or part by
        // as much: a point of the curve that far from the apex, thousands
        // of times the offset.
        let gamma = reach * reach - sphere.radius() * sphere.radius();
        let along = if gamma > 0.0 { gamma.sqrt() } else { 0.0 };
        let (p, q) = (centre.z * FRAC_PI_6.cos(), centre.x * FRAC_PI_6.sin());
        let turn = ((along - p) / q).acos();
        let generator = Vector::new(
            FRAC_PI_6.sin() * turn.cos(),
            FRAC_PI_6.sin() * turn.sin(),
            FRAC_PI_6.cos(),
        );
        let point = Point::ORIGIN + generator * (along + (along * along - gamma).max(0.0).sqrt());
        assert!(point.distance(Point::ORIGIN) > 1e-6, "{case}");
        let missed = approach(&result, point);
        assert!(missed <= TOL.confusion, "{case}: {missed:e} from the curve");
    }
    let through = Sphere::new(centre, reach).unwrap();
    let result = cone.intersect(&through, TOL);
    assert_exact_on_both(&result, &cone, &through, "through the apex");
    assert_eq!(result.contact_points().len(), 1);
}

/// A cone, its apex `offset` above `(0, 0, 1)`, whose generator nearest
/// the plane `z = 1` rises from it by `tilt` along `x`.
fn cone_beside(offset: f64, tilt: f64) -> Cone {
    let half_angle = 0.5;
    let turned = half_angle + tilt;
    let axis = Vector::new(turned.cos(), 0.0, turned.sin());
    Cone::new(Point::new(0.0, 0.0, 1.0 + offset), axis, half_angle, 0.0).unwrap()
}

#[test]
fn test_a_cones_apex_a_hair_off_a_cylinder_or_a_cone_keeps_the_curve_beside_it() {
    // Both hold `(0, 0, 1)` with their normal along `z`. In the plane
    // `y = 0` the cone's nearest generator meets the circle of the
    // cylinder and the generator of the other cone at points known in
    // closed form, up to thousands of times the offset from the apex.
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Y, 1.0).unwrap();
    let slant = 0.4f64;
    let other = Cone::new(
        Point::new(-2.0, 0.0, 1.0),
        Vector::new(slant.cos(), 0.0, -slant.sin()),
        slant,
        0.0,
    )
    .unwrap();
    for placement in placements() {
        for (offset, tilt) in [(1e-9, 1e-4), (-1e-9, 1e-4), (1e-10, 1e-5), (-1e-10, 1e-6)] {
            let case = format!("offset {offset:e}, tilt {tilt:e}");
            let cone = cone_beside(offset, tilt);
            let along = Vector::new(tilt.cos(), 0.0, tilt.sin());
            // `|apex + s along|² = 1`, the root nearer the apex.
            let height = 1.0 + offset;
            let half_linear = height * tilt.sin();
            let constant = offset * (2.0 + offset);
            let on_cylinder =
                -constant / (half_linear + (half_linear * half_linear - constant).max(0.0).sqrt());
            let on_other = -offset / tilt.sin();
            let turned = cone.transformed(placement).unwrap();

            if half_linear * half_linear > constant {
                let cylinder = cylinder.transformed(placement).unwrap();
                let point = placement.apply_point(cone.apex() + along * on_cylinder);
                for swapped in [false, true] {
                    let result = if swapped {
                        cylinder.intersect(&turned, TOL)
                    } else {
                        turned.intersect(&cylinder, TOL)
                    };
                    assert!(result.is_complete(), "{case}: the cylinder");
                    assert_eq!(result.method(), IntersectionMethod::Exact, "{case}");
                    let missed = approach(&result, point);
                    assert!(missed <= TOL.confusion, "{case}: {missed:e} (cylinder)");
                }
            }
            let other = other.transformed(placement).unwrap();
            let point = placement.apply_point(cone.apex() + along * on_other);
            for swapped in [false, true] {
                let result = if swapped {
                    other.intersect(&turned, TOL)
                } else {
                    turned.intersect(&other, TOL)
                };
                assert!(result.is_complete(), "{case}: the cone");
                assert_eq!(result.method(), IntersectionMethod::Exact, "{case}");
                let missed = approach(&result, point);
                assert!(missed <= TOL.confusion, "{case}: {missed:e} (cone)");
            }
        }
    }
}

// #563: a sphere on a torus's centre circle, a hair wider than the tube.

#[test]
fn test_a_sphere_in_a_torus_a_hair_wider_than_the_tube_keeps_its_two_loops() {
    let (major, minor) = (3.0, 1.0);
    for placement in placements() {
        let torus = Torus::new(Point::ORIGIN, Vector::Z, major, minor)
            .unwrap()
            .transformed(placement)
            .unwrap();
        for wider in [1.1e-7, 9e-8, 5e-8, 1e-9, 1e-11, 1e-12] {
            let sphere = Sphere::new(Point::new(major, 0.0, 0.0), minor + wider)
                .unwrap()
                .transformed(placement)
                .unwrap();
            let result = torus.intersect(&sphere, TOL);
            let case = format!("{wider:e} wider");
            assert_exact_on_both(&result, &torus, &sphere, &case);
            assert_eq!(names(&result), ["loop", "loop"], "{case}");
            assert!(result.contact_points().is_empty(), "{case}");
            for (piece, side) in result.curves().iter().zip([1.0, -1.0]) {
                assert!(!piece.tangent, "{case}");
                // On the inner equator, `φ²/2 = (ρ² − r²) / (2R(R − r))`.
                let radius = minor + wider;
                let cos = 1.0 - (radius * radius - minor * minor) / (2.0 * major * (major - minor));
                let angle = cos.acos();
                let nearest = [angle, -angle]
                    .map(|a| {
                        let inner =
                            Point::ORIGIN + Vector::new(a.cos(), a.sin(), 0.0) * (major - minor);
                        piece
                            .curve
                            .project_point(placement.apply_point(inner), TOL)
                            .distance
                    })
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                assert!(nearest <= TOL.confusion, "{case}, side {side}: {nearest:e}");
            }
        }
        for within in [0.0, 1e-14] {
            let sphere = Sphere::new(Point::new(major, 0.0, 0.0), minor + within)
                .unwrap()
                .transformed(placement)
                .unwrap();
            let result = torus.intersect(&sphere, TOL);
            assert_eq!(names(&result), ["circle"]);
            assert!(result.curves()[0].tangent);
        }
    }
}

#[test]
fn test_a_sphere_a_hair_off_the_centre_circle_keeps_its_loop_to_its_sharp_tips() {
    // Of the tube's radius, centred `out` from the centre circle: through
    // the torus on the outer half of the tube circle alone, one loop, its
    // tips turning within about `out`.
    let (major, minor) = (50.0, 6.19304696029387);
    for placement in placements() {
        let torus = Torus::new(Point::ORIGIN, Vector::Z, major, minor)
            .unwrap()
            .transformed(placement)
            .unwrap();
        for out in [2e-7, 1e-7, 1e-9, 1e-11] {
            let centre = Point::new(major + out, 0.0, 0.0);
            let sphere = Sphere::new(centre, minor)
                .unwrap()
                .transformed(placement)
                .unwrap();
            let result = torus.intersect(&sphere, TOL);
            let case = format!("{out:e} out");
            assert_exact_on_both(&result, &torus, &sphere, &case);
            assert_eq!(names(&result), ["loop"], "{case}");
            // `φ²/2 = r (δ cos v) / (R (R + r cos v))` to first order.
            let out = centre.x - major;
            for v in [0.0f64, 0.6, -0.9, 1.3] {
                let across = major + minor * v.cos();
                let angle = (2.0 * minor * out * v.cos() / (major * across)).sqrt();
                for angle in [angle, -angle] {
                    let on =
                        Point::new(across * angle.cos(), across * angle.sin(), minor * v.sin());
                    let missed = approach(&result, placement.apply_point(on));
                    assert!(missed <= TOL.confusion, "{case}, {v}: {missed:e}");
                }
            }
        }
    }
}

// #564: cones with a generator each along one direction, one cone's
// directions inside the other's.

#[test]
fn test_cones_sharing_a_generators_direction_from_inside_run_off_once() {
    for (tilt, half_angle) in [
        (10.0f64, 40.0f64),
        (20.0, 50.0),
        (5.0, 35.0),
        (25.0, 55.0),
        (7.0, 37.0),
        (15.0, 45.0),
        (10.0, 20.0),
    ] {
        let tilted = tilt.to_radians();
        let axis = Vector::new(tilted.sin(), 0.0, tilted.cos());
        let first = upright(FRAC_PI_6);
        for side in [1.0, -1.0] {
            // Either way along the same double cone.
            let second = Cone::from_apex(
                Point::new(0.0, 0.0, 1.0),
                axis * side,
                half_angle.to_radians(),
            )
            .unwrap();
            let case = format!("tilt {tilt}, half-angle {half_angle}, axis {side}");
            for result in [first.intersect(&second, TOL), second.intersect(&first, TOL)] {
                assert_exact_on_both(&result, &first, &second, &case);
                assert_eq!(
                    names(&result)
                        .iter()
                        .filter(|name| **name == "branch")
                        .count(),
                    1,
                    "{case}: {:?}",
                    names(&result)
                );
                for piece in result.curves() {
                    let (start, end) = piece.curve.bounds();
                    let middle = 0.5 * (start.max(-1.0) + end.min(1.0));
                    let near = piece.curve.point_at(middle).distance(Point::ORIGIN);
                    assert!(near < 100.0, "{case}: {near:e} from the apex");
                }
            }
        }
    }
}

// #565: circles that cross where the torus is touched twice.

#[test]
fn test_circles_through_two_touching_points_of_a_torus_list_them() {
    let (major, minor): (f64, f64) = (3.0, 1.0);
    let torus = Torus::new(Point::ORIGIN, Vector::Z, major, minor).unwrap();
    let (sin, cos) = (minor / major).asin().sin_cos();
    let plane = Plane::new(Point::ORIGIN, Vector::new(-sin, 0.0, cos)).unwrap();
    let across = 1.5_f64.sqrt();
    let sphere = Sphere::new(
        Point::new(across, 0.0, 2.0),
        (major - across).hypot(2.0) + minor,
    )
    .unwrap();
    let flat = torus.intersect(&plane, TOL);
    let round = torus.intersect(&sphere, TOL);
    assert_exact_on_both(&flat, &torus, &plane, "Villarceau");
    assert_exact_on_both(&round, &torus, &sphere, "touching twice");
    for (result, case) in [
        (&flat, "Villarceau"),
        (&round, "touching twice"),
        (&plane.intersect(&torus, TOL), "Villarceau, swapped"),
        (&sphere.intersect(&torus, TOL), "touching twice, swapped"),
    ] {
        assert_eq!(names(result), ["circle", "circle"], "{case}");
        let [first, second] = result.contact_points() else {
            panic!("{case}: {} contact points", result.contact_points().len());
        };
        assert!(first.distance(*second) > 1.0, "{case}");
        for contact in [first, second] {
            for piece in result.curves() {
                let distance = piece.curve.project_point(*contact, TOL).distance;
                assert!(distance <= 1e-12, "{case}: {distance:e} off a circle");
            }
        }
    }
    // Two circles that do not cross where the surfaces touch list none.
    let meridians = torus.intersect(&Plane::new(Point::ORIGIN, Vector::Y).unwrap(), TOL);
    assert_eq!(names(&meridians), ["circle", "circle"]);
    assert!(meridians.contact_points().is_empty());
    let spindle = Torus::new(Point::ORIGIN, Vector::Z, 1.0, 2.0).unwrap();
    let lens = spindle.intersect(&Plane::new(Point::ORIGIN, Vector::Y).unwrap(), TOL);
    assert!(lens.contact_points().is_empty());
}
