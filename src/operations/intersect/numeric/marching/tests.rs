use super::*;
use crate::Vector;
use crate::geometry::curves::ParametricCurve;
use crate::operations::intersect::SurfaceSurfaceRegion;

#[test]
fn test_marching_plane_plane_line() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let xy = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let zy = Plane::new(Point::ORIGIN, Vector::X).unwrap();
    let curves = marched_curves(&xy, &zy, tol);
    assert_eq!(curves.len(), 1);
    // The traced line runs along Y through the origin.
    for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let p = curves[0].point_at(t);
        assert!(p.x.abs() < 1e-6, "{p:?}");
        assert!(p.z.abs() < 1e-6, "{p:?}");
    }
}

#[test]
fn test_marching_plane_sphere_circle() {
    use crate::{Plane, Sphere};
    let tol = Tolerance::DEFAULT;
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    let curves = marched_curves(&plane, &sphere, tol);
    assert_eq!(curves.len(), 1);
    // Approximate fit: residuals within marching scale (not confusion).
    for t in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0] {
        let p = curves[0].point_at(t);
        assert!(plane.project_point(p, tol).distance < 1e-3, "{p:?}");
        assert!(sphere.project_point(p, tol).distance < 1e-3, "{p:?}");
    }
}

#[test]
fn test_marching_loop_is_traced_once() {
    use crate::{Plane, Sphere};
    let tol = Tolerance::DEFAULT;
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    let curves = marched_curves(&plane, &sphere, tol);
    let curve = assert_one_curve_on_both(&curves, &plane, &sphere);
    let (t0, t1) = curve.bounds();
    let n = 2000;
    let length: f64 = (0..n)
        .map(|k| {
            let at = |k: usize| curve.point_at(t0 + (t1 - t0) * k as f64 / n as f64);
            at(k).distance(at(k + 1))
        })
        .sum();
    let circumference = 4.0 * std::f64::consts::PI;
    assert!(
        (length - circumference).abs() < 1e-3 * circumference,
        "{length}"
    );
}

/// Asserts one traced curve whose samples lie on both surfaces.
fn assert_one_curve_on_both<A, B>(curves: &[BSplineCurve], a: &A, b: &B) -> BSplineCurve
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let tol = Tolerance::DEFAULT;
    assert_eq!(curves.len(), 1);
    let curve = curves[0].clone();
    let (t0, t1) = curve.bounds();
    for k in 0..=40 {
        let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 40.0);
        assert!(a.project_point(p, tol).distance < 1e-3, "{p:?}");
        assert!(b.project_point(p, tol).distance < 1e-3, "{p:?}");
    }
    curve
}

#[test]
fn test_marching_plane_sphere_off_grid_heights() {
    use crate::{Plane, Sphere};
    let tol = Tolerance::DEFAULT;
    let sphere = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    // No grid row of either surface lands on these circles.
    for h in [0.3, 0.8, -0.45, 0.123] {
        let plane = Plane::new(Point::new(0.0, 0.0, h), Vector::Z).unwrap();
        let curves = marched_curves(&plane, &sphere, tol);
        let curve = assert_one_curve_on_both(&curves, &plane, &sphere);
        let r = (1.0 - h * h).sqrt();
        for t in [0.0, 0.3, 0.6, 0.9] {
            let p = curve.point_at(t);
            assert!((p.x.hypot(p.y) - r).abs() < 1e-3, "h = {h}: {p:?}");
        }
    }
}

#[test]
fn test_marching_cylinder_offset_sphere() {
    use crate::{Cylinder, Sphere};
    let tol = Tolerance::DEFAULT;
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let sphere = Sphere::new(Point::new(0.8, 0.0, 0.0), 1.78).unwrap();
    let curves = marched_curves(&cylinder, &sphere, tol);
    assert_one_curve_on_both(&curves, &cylinder, &sphere);
}

#[test]
fn test_marching_shallow_angle_spheres() {
    use crate::Sphere;
    let tol = Tolerance::DEFAULT;
    // Unit spheres whose centers are `d` apart meet at about `d`
    // radians, on the circle z = d/2.
    let a = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    for d in [0.05, 0.0175] {
        let b = Sphere::new(Point::new(0.0, 0.0, d), 1.0).unwrap();
        let curves = marched_curves(&a, &b, tol);
        let curve = assert_one_curve_on_both(&curves, &a, &b);
        let r = (1.0 - d * d / 4.0).sqrt();
        for t in [0.0, 0.3, 0.6, 0.9] {
            let p = curve.point_at(t);
            assert!((p.z - d / 2.0).abs() < 1e-3, "d = {d}: {p:?}");
            assert!((p.x.hypot(p.y) - r).abs() < 1e-3, "d = {d}: {p:?}");
        }
    }
}

#[test]
fn test_marching_small_loop() {
    // A loop much smaller than the default step: the step follows the
    // curvature.
    use crate::{Plane, Sphere};
    let tol = Tolerance::DEFAULT;
    let plane = Plane::new(Point::new(0.0, 0.0, 0.003), Vector::Z).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 0.01).unwrap();
    let curves = marched_curves(&plane, &sphere, tol);
    let curve = assert_one_curve_on_both(&curves, &plane, &sphere);
    let r = (1e-4f64 - 9e-6).sqrt();
    for t in [0.0, 0.3, 0.6, 0.9] {
        let p = curve.point_at(t);
        assert!((p.x.hypot(p.y) - r).abs() < 1e-4, "{p:?}");
    }
}

#[test]
fn test_marching_open_trace_is_not_closed() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let xy = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let zy = Plane::new(Point::ORIGIN, Vector::X).unwrap();
    let curves = marched_curves(&xy, &zy, tol);
    assert_eq!(curves.len(), 1);
    let (t0, t1) = curves[0].bounds();
    let gap = curves[0].point_at(t0).distance(curves[0].point_at(t1));
    assert!(gap > 10.0, "open line fitted as a loop: end gap {gap}");
}

/// Polyline length of a traced curve.
fn traced_length(curve: &BSplineCurve) -> f64 {
    let (t0, t1) = curve.bounds();
    let n = 4000;
    let at = |k: usize| curve.point_at(t0 + (t1 - t0) * k as f64 / n as f64);
    (0..n).map(|k| at(k).distance(at(k + 1))).sum()
}

/// The torus of radii 3 and 1 about z, and the plane through its
/// center tilted `asin(1/3) + d` about y.
fn villarceau_pair(d: f64) -> (crate::Torus, crate::Plane) {
    let torus = crate::Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let a = (1.0f64 / 3.0).asin() + d;
    let plane = crate::Plane::new(Point::ORIGIN, Vector::new(-a.sin(), 0.0, a.cos())).unwrap();
    (torus, plane)
}

#[test]
fn test_marching_stops_at_a_self_crossing() {
    // Issue #7: at the Villarceau tilt the section is two circles of
    // radius 3 crossing where the plane touches the tube. A trace used
    // to turn onto the other circle there and cover an arc twice.
    let tol = Tolerance::DEFAULT;
    let (torus, plane) = villarceau_pair(0.0);
    let curves = marched_curves(&torus, &plane, tol);
    assert!(!curves.is_empty());
    for curve in &curves {
        let (t0, t1) = curve.bounds();
        for k in 0..=40 {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 40.0);
            assert!(torus.project_point(p, tol).distance < 1e-3, "{p:?}");
            assert!(plane.project_point(p, tol).distance < 1e-3, "{p:?}");
        }
    }
    let total: f64 = curves.iter().map(traced_length).sum();
    let expected = 4.0 * std::f64::consts::PI * 3.0;
    assert!(
        (total - expected).abs() < 1e-3 * expected,
        "total length {total}, expected {expected}: {:?}",
        curves.iter().map(traced_length).collect::<Vec<_>>()
    );
}

#[test]
fn test_marching_near_the_villarceau_tilt_gives_two_loops() {
    let tol = Tolerance::DEFAULT;
    for d in [-1e-3, 1e-3] {
        let (torus, plane) = villarceau_pair(d);
        let curves = marched_curves(&torus, &plane, tol);
        assert_eq!(curves.len(), 2, "d = {d}");
        for curve in &curves {
            let (t0, t1) = curve.bounds();
            let gap = curve.point_at(t0).distance(curve.point_at(t1));
            assert!(gap < 1e-6, "d = {d}: open curve, end gap {gap}");
        }
    }
}

#[test]
fn test_segment_meets_box() {
    let unit = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let meets = |p: [f64; 3], q: [f64; 3]| {
        segment_meets_box(
            Point::new(p[0], p[1], p[2]),
            Point::new(q[0], q[1], q[2]),
            &unit,
        )
    };
    assert!(meets([-1.0, 0.5, 0.5], [2.0, 0.5, 0.5]));
    assert!(meets([0.2, 0.3, 0.4], [0.2, 0.3, 0.4]));
    assert!(meets([-1.0, -1.0, 0.5], [0.0, 0.0, 0.5]));
    assert!(!meets([-1.0, 0.5, 0.5], [-0.1, 0.5, 0.5]));
    assert!(!meets([-1.0, 0.0, 0.5], [0.0, -1.0, 0.5]));
    assert!(!meets([0.5, 0.5, 2.0], [0.5, 0.6, 2.0]));
}

/// Asserts every traced curve is closed and lies on both surfaces.
fn assert_closed_on_both<A, B>(curves: &[BSplineCurve], a: &A, b: &B)
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let tol = Tolerance::DEFAULT;
    for curve in curves {
        let (t0, t1) = curve.bounds();
        let gap = curve.point_at(t0).distance(curve.point_at(t1));
        assert!(gap < 1e-6, "open curve, end gap {gap}");
        for k in 0..=40 {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 40.0);
            assert!(a.project_point(p, tol).distance < 1e-3, "{p:?}");
            assert!(b.project_point(p, tol).distance < 1e-3, "{p:?}");
        }
    }
}

#[test]
fn test_marching_finds_skew_cylinders_far_from_the_origin() {
    // The cylinders meet around x = 500, 500 along the first cylinder's
    // axis from its origin, in one loop about 510 long: each grid window
    // is placed on the other cylinder, wherever its parameters start.
    use crate::Cylinder;
    let tol = Tolerance::DEFAULT;
    let along_x = Cylinder::new(Point::ORIGIN, Vector::X, 50.0).unwrap();
    let along_y = Cylinder::new(Point::new(500.0, 0.0, 30.0), Vector::Y, 50.0).unwrap();
    // The same second cylinder, its parameters measured from y = 300.
    let along_y_far = Cylinder::new(Point::new(500.0, 300.0, 30.0), Vector::Y, 50.0).unwrap();
    for curves in [
        marched_curves(&along_x, &along_y, tol),
        marched_curves(&along_y, &along_x, tol),
        marched_curves(&along_x, &along_y_far, tol),
    ] {
        assert!((1..=2).contains(&curves.len()), "{} curves", curves.len());
        assert_closed_on_both(&curves, &along_x, &along_y);
        for curve in &curves {
            let (t0, t1) = curve.bounds();
            for k in 0..=20 {
                let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 20.0);
                assert!((p.x - 500.0).abs() <= 50.0 + 1e-6, "{p:?}");
            }
        }
    }
}

#[test]
fn test_marching_steinmetz_cylinders_trace_both_ellipses() {
    // Equal radii, perpendicular axes crossing: two ellipses of
    // semi-axes 1 and sqrt(2), crossing where the cylinders touch, at
    // (0, 0, +-1). Traces stop at a crossing (no marching through
    // tangent points), so each ellipse comes as its two halves.
    use crate::Cylinder;
    let tol = Tolerance::DEFAULT;
    let along_x = Cylinder::new(Point::ORIGIN, Vector::X, 1.0).unwrap();
    let along_y = Cylinder::new(Point::ORIGIN, Vector::Y, 1.0).unwrap();
    let curves = marched_curves(&along_x, &along_y, tol);
    assert_eq!(curves.len(), 4);
    for curve in &curves {
        let (t0, t1) = curve.bounds();
        for end in [t0, t1] {
            let p = curve.point_at(end);
            assert!((p.z.abs() - 1.0).abs() < 1e-6, "{p:?}");
        }
        for k in 0..=40 {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 40.0);
            assert!(along_x.project_point(p, tol).distance < 1e-3, "{p:?}");
            assert!(along_y.project_point(p, tol).distance < 1e-3, "{p:?}");
        }
    }
    // Two ellipse perimeters (Ramanujan's approximation).
    let (a, b) = (2f64.sqrt(), 1.0);
    let h = ((a - b) / (a + b)).powi(2);
    let perimeter =
        std::f64::consts::PI * (a + b) * (1.0 + 3.0 * h / (10.0 + (4.0 - 3.0 * h).sqrt()));
    let total: f64 = curves.iter().map(traced_length).sum();
    assert!(
        (total - 2.0 * perimeter).abs() < 1e-3 * perimeter,
        "{total}"
    );
}

#[test]
fn test_marching_oblique_torus_plane() {
    use crate::{Plane, Torus};
    let tol = Tolerance::DEFAULT;
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let tilt: f64 = 0.6;
    let plane = Plane::new(
        Point::new(0.5, 0.0, 0.2),
        Vector::new(-tilt.sin(), 0.0, tilt.cos()),
    )
    .unwrap();
    let curves = marched_curves(&torus, &plane, tol);
    assert_eq!(curves.len(), 2);
    assert_closed_on_both(&curves, &torus, &plane);
}

/// Asserts every traced curve lies on both surfaces.
fn assert_on_both<A, B>(curves: &[BSplineCurve], a: &A, b: &B)
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let tol = Tolerance::DEFAULT;
    for curve in curves {
        let (t0, t1) = curve.bounds();
        for k in 0..=40 {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 40.0);
            assert!(a.project_point(p, tol).distance < 1e-3, "{p:?}");
            assert!(b.project_point(p, tol).distance < 1e-3, "{p:?}");
        }
    }
}

/// A cubic wall waving between x = 0.1 and x = 0.4 over y in
/// `[-2.5, 2.5]`, extruded along z over `[-3, 3]`.
fn extruded_wall() -> crate::geometry::surfaces::BSplineSurface {
    let poles = (0..6)
        .map(|i| {
            let y = -2.5 + i as f64;
            let x = if i % 2 == 0 { 0.4 } else { 0.1 };
            vec![Point::new(x, y, -3.0), Point::new(x, y, 3.0)]
        })
        .collect();
    crate::geometry::surfaces::BSplineSurface::new(
        3,
        1,
        poles,
        vec![0.0, 1.0, 2.0, 3.0],
        vec![4, 1, 1, 4],
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap()
}

#[test]
fn test_cylinder_along_an_extruded_wall_keeps_the_wall_seeds() {
    // Every ruling runs along (or nearly along) the extrusion, so the
    // wall's own grid seeds find the two curves.
    use crate::{Cylinder, Intersect};
    let tol = Tolerance::DEFAULT;
    let wall = extruded_wall();
    let tilt = 3f64.to_radians();
    for axis in [Vector::Z, Vector::new(0.0, tilt.sin(), tilt.cos())] {
        let cylinder = Cylinder::new(Point::ORIGIN, axis, 1.0).unwrap();
        let result = cylinder.intersect(&wall, tol);
        let curves: Vec<BSplineCurve> = result
            .curves()
            .iter()
            .map(|c| c.curve.as_bspline().unwrap().clone())
            .collect();
        assert_eq!(curves.len(), 2, "axis {axis:?}");
        assert_on_both(&curves, &cylinder, &wall);
    }
}

#[test]
fn test_marching_parallel_cylinders_seed_from_circles() {
    // Every ruling is parallel to the other axis; a circle meets both
    // lines of the intersection.
    use crate::Cylinder;
    let tol = Tolerance::DEFAULT;
    let first = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let second = Cylinder::new(Point::new(0.5, 0.0, 0.0), Vector::Z, 1.0).unwrap();
    let curves = marched_curves(&first, &second, tol);
    assert_eq!(curves.len(), 2);
    assert_on_both(&curves, &first, &second);
}

#[test]
fn test_marching_sphere_between_torus_meridians() {
    // Spheres centred halfway between two seeding meridians of the
    // torus: the meridians on either side miss them, or lie wholly
    // inside the large one, so the grids find the curves.
    use crate::{Sphere, Torus};
    let tol = Tolerance::DEFAULT;
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let azimuth = 7.5f64.to_radians();
    for (distance, radius, count) in [(3.0, 1.2, 2), (4.0, 0.3, 1), (4.0, 0.15, 1), (2.0, 0.25, 1)]
    {
        let centre = Point::new(distance * azimuth.cos(), distance * azimuth.sin(), 0.0);
        let sphere = Sphere::new(centre, radius).unwrap();
        let curves = marched_curves(&sphere, &torus, tol);
        assert_eq!(curves.len(), count, "radius {radius} at {distance}");
        assert_closed_on_both(&curves, &sphere, &torus);
    }
}

#[test]
fn test_marching_against_a_torus_finds_what_the_grid_finds() {
    // Random spheres, cylinders and cones about a torus: wherever the
    // grid seeds find curves, so does the seeding.
    use crate::{Cone, Cylinder, Sphere, Torus};
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let mut state = 42u64;
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    fn check<S: ParametricSurface>(surface: &S, torus: &crate::Torus, case: usize) {
        let tol = Tolerance::DEFAULT;
        if !grid_marching(surface, torus, tol).is_empty() {
            assert!(
                !marched_curves(surface, torus, tol).is_empty(),
                "case {case}"
            );
        }
    }
    for case in 0..24 {
        let azimuth = next() * std::f64::consts::TAU;
        let distance = 1.5 + 3.0 * next();
        let height = -1.5 + 3.0 * next();
        let centre = Point::new(distance * azimuth.cos(), distance * azimuth.sin(), height);
        let radius = 0.1 + 1.5 * next();
        let axis = Vector::new(next() - 0.5, next() - 0.5, next() - 0.5);
        check(&Sphere::new(centre, radius).unwrap(), &torus, case);
        check(
            &Cylinder::new(centre, axis, 0.1 + 0.6 * next()).unwrap(),
            &torus,
            case,
        );
        let (half_angle, reference) = (0.1 + 0.5 * next(), 0.1 + 0.6 * next());
        check(
            &Cone::new(centre, axis, half_angle, reference).unwrap(),
            &torus,
            case,
        );
    }
}

/// The straight wall along the diagonal of the xy plane over 280,
/// extruded along z over `[-1, 1]`, with one pole pushed off by `bump`
/// at `at` along it, its neighbours `width` apart, with the given knots
/// (uniform when `None`).
fn bumped_wall(
    bump: f64,
    width: f64,
    at: f64,
    knots: Option<&[f64]>,
) -> crate::geometry::surfaces::BSplineSurface {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let along = [
        0.0,
        40.0,
        80.0,
        120.0,
        at - 2.0 * width,
        at - width,
        at,
        at + width,
        at + 2.0 * width,
        200.0,
        240.0,
        280.0,
    ];
    let poles = along
        .iter()
        .enumerate()
        .map(|(i, &s)| {
            let off = if i == 6 { bump } else { 0.0 };
            let (x, y) = ((s + off) * r, (s - off) * r);
            vec![Point::new(x, y, -1.0), Point::new(x, y, 1.0)]
        })
        .collect::<Vec<_>>();
    let knots: Vec<f64> = knots.map_or_else(
        || (0..=poles.len() - 3).map(|k| k as f64).collect(),
        <[f64]>::to_vec,
    );
    let mut multiplicities = vec![1; knots.len()];
    multiplicities[0] = 4;
    *multiplicities.last_mut().unwrap() = 4;
    crate::geometry::surfaces::BSplineSurface::new(
        3,
        1,
        poles,
        knots,
        multiplicities,
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap()
}

#[test]
fn test_marching_does_not_step_over_a_small_bump() {
    // A straight run with one small bump whose ends have the same
    // tangent: a long step across it would see no turn.
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    // Chord-length knots, and a wide span before narrow ones at the
    // bump: a step must not cross the narrow spans in one go.
    let chord_length = [
        0.0, 40.0, 80.0, 120.0, 149.0, 149.5, 150.0, 150.5, 151.0, 280.0,
    ];
    let wide_then_narrow = [0.0, 1.0, 2.0, 3.0, 3.001, 3.002, 3.003, 3.004, 3.005, 4.0];
    for (bump, width, at, knots) in [
        (0.05, 0.25, 125.0, None),
        (0.02, 0.1, 150.0, None),
        (0.2, 0.5, 175.0, None),
        (0.02, 0.1, 150.0, Some(&chord_length[..])),
        (0.05, 0.25, 150.0, Some(&wide_then_narrow[..])),
        (0.2, 0.5, 150.0, Some(&wide_then_narrow[..])),
    ] {
        let wall = bumped_wall(bump, width, at, knots);
        let curves = marched_curves(&plane, &wall, tol);
        assert_eq!(curves.len(), 1, "bump {bump} at {at}");
        let curve = &curves[0];
        let knots = curve.knots();
        for span in knots.windows(2) {
            for k in 0..20 {
                let p = curve.point_at(span[0] + (span[1] - span[0]) * k as f64 / 20.0);
                assert!(
                    wall.project_point(p, tol).distance < 1e-3,
                    "bump {bump}: {p:?}"
                );
                assert!(p.z.abs() < 1e-3, "{p:?}");
            }
        }
    }
}

/// A wall of degree 1 along x over `[0, 100]`, extruded along z over
/// `[-1, 1]`, at unit speed except over a tent of height `bump` on
/// `[at, at + 2 * half]`, whose three knots are `cluster` apart: the
/// speed jumps there by a factor `half / cluster`.
fn tent_wall(
    bump: f64,
    half: f64,
    at: f64,
    cluster: f64,
) -> crate::geometry::surfaces::BSplineSurface {
    let along = [0.0, at, at + half, at + 2.0 * half, 100.0];
    let poles = along
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            let y = if i == 2 { bump } else { 0.0 };
            vec![Point::new(x, y, -1.0), Point::new(x, y, 1.0)]
        })
        .collect::<Vec<_>>();
    let knots = vec![
        0.0,
        at,
        at + 0.5 * cluster,
        at + cluster,
        100.0 - 2.0 * half + cluster,
    ];
    crate::geometry::surfaces::BSplineSurface::new(
        1,
        1,
        poles,
        knots,
        vec![2, 1, 1, 1, 2],
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap()
}

#[test]
fn test_marching_does_not_skip_a_tent_in_a_knot_cluster() {
    // The tent's knots are so close in parameter that their spans look
    // tiny at the step's average speed, while they are 0.1 to 1 long
    // in space: a step must not cross them whole. The curve breaks at
    // the tent's three corners into four pieces, each on both surfaces
    // and between consecutive corners, so none is skipped or traced
    // twice.
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let at = 50.0;
    for (cluster, bump, half, z0) in [
        (5e-8, 0.05, 0.05, 0.0),
        (5e-8, 0.2, 0.1, 0.0),
        (5e-8, 0.5, 0.5, 0.3),
        (1e-8, 0.05, 0.05, 0.3),
    ] {
        let wall = tent_wall(bump, half, at, cluster);
        let plane = Plane::new(Point::new(0.0, 0.0, z0), Vector::Z).unwrap();
        let result = marching_intersection(&plane, &wall, None, tol);
        let curves: Vec<&BSplineCurve> = result
            .curves()
            .iter()
            .map(|piece| match &piece.curve {
                Curve::BSpline(curve) => curve,
                _ => panic!("a numeric curve is a B-spline"),
            })
            .collect();
        assert_eq!(curves.len(), 4, "cluster {cluster:e} bump {bump}");
        // In the tent's spans, rounding the wall's parameter moves its
        // point by more than the confusion: the fits in its parameters
        // keep to the curve no closer, and the result says so (#311).
        let loose: Vec<f64> = result
            .curves()
            .iter()
            .map(|piece| piece.deviation)
            .filter(|&deviation| deviation > tol.confusion)
            .collect();
        assert!(loose.iter().all(|&deviation| deviation < 1e-5), "{loose:?}");
        if !loose.is_empty() {
            assert!(loose_fit_regions(&result) >= 1);
        }
        // The distance to the wall, exactly: to the polyline through
        // its corners in the xy plane (its projection misreports inside
        // the tiny knot spans).
        let corners = [
            (0.0, 0.0),
            (at, 0.0),
            (at + half, bump),
            (at + 2.0 * half, 0.0),
            (100.0, 0.0),
        ];
        let wall_distance = |p: Point| {
            corners
                .windows(2)
                .map(|side| {
                    let ((ax, ay), (bx, by)) = (side[0], side[1]);
                    let (dx, dy) = (bx - ax, by - ay);
                    let along =
                        (((p.x - ax) * dx + (p.y - ay) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
                    (p.x - ax - along * dx).hypot(p.y - ay - along * dy)
                })
                .fold(f64::INFINITY, f64::min)
        };
        let mut extents = Vec::new();
        for curve in &curves {
            let (mut lowest, mut highest) = (f64::INFINITY, f64::NEG_INFINITY);
            let knots = curve.knots();
            for span in knots.windows(2) {
                for k in 0..=20 {
                    let p = curve.point_at(span[0] + (span[1] - span[0]) * k as f64 / 20.0);
                    lowest = lowest.min(p.x);
                    highest = highest.max(p.x);
                    assert!(
                        wall_distance(p) < 1e-3,
                        "cluster {cluster:e} bump {bump}: {p:?}"
                    );
                    assert!((p.z - z0).abs() < 1e-3, "{p:?}");
                }
            }
            extents.push((lowest, highest));
        }
        extents.sort_by(|a, b| a.0.total_cmp(&b.0));
        for ((lowest, highest), ends) in extents.iter().zip(corners.windows(2)) {
            assert!(
                (lowest - ends[0].0).abs() < 1e-3 && (highest - ends[1].0).abs() < 1e-3,
                "cluster {cluster:e} bump {bump}: piece [{lowest}, {highest}] for {ends:?}"
            );
        }
    }
}

/// The cone of half-angle 0.3 about `z` and the cylinder of radius 0.5
/// whose axis is parallel to one of its generators, off the apex, both
/// moved by `offset`: the intersection runs to infinity.
fn cone_and_generator_cylinder(offset: Vector) -> (crate::Cone, crate::Cylinder) {
    use crate::{Cone, Cylinder};
    let cone = Cone::new(Point::ORIGIN + offset, Vector::Z, 0.3, 1.0).unwrap();
    let generator = Vector::new(0.3f64.sin(), 0.0, 0.3f64.cos());
    let cylinder = Cylinder::new(Point::new(1.0, 0.0, 0.0) + offset, generator, 0.5).unwrap();
    (cone, cylinder)
}

#[test]
fn test_marching_cuts_an_unbounded_branch_and_reports_it() {
    let tol = Tolerance::DEFAULT;
    let (cone, cylinder) = cone_and_generator_cylinder(Vector::ZERO);
    let result = marching_intersection(&cone, &cylinder, None, tol);
    let Completeness::Incomplete { reason, regions } = result.completeness() else {
        panic!(
            "expected an incomplete result, got {:?}",
            result.completeness()
        );
    };
    assert_eq!(*reason, IncompleteReason::Unbounded);
    assert!(!result.curves().is_empty());
    // Each branch ends where the trace left the box, and that point lies
    // in the region reported for the cut.
    for piece in result.curves() {
        let (t0, t1) = piece.curve.bounds();
        for end in [piece.curve.point_at(t0), piece.curve.point_at(t1)] {
            let inside = |r: &SurfaceSurfaceRegion| {
                let (lo, hi) = (r.min_corner, r.max_corner);
                let tol = 1e-6;
                (lo.x - tol..=hi.x + tol).contains(&end.x)
                    && (lo.y - tol..=hi.y + tol).contains(&end.y)
                    && (lo.z - tol..=hi.z + tol).contains(&end.z)
            };
            assert!(regions.iter().any(inside), "{end:?} lies in no cut region");
        }
        if let Curve::BSpline(fit) = &piece.curve {
            assert!(fit.poles().len() < 2000, "{} poles", fit.poles().len());
        }
    }
    let curves = marched_curves(&cone, &cylinder, tol);
    assert_on_both(&curves, &cone, &cylinder);
}

#[test]
fn test_marching_within_a_box_ends_unbounded_branches_on_it() {
    // The caller's box is larger than the guessed one: the branches reach
    // past the guess, end on the faces of the box, and are not cut.
    let tol = Tolerance::DEFAULT;
    let (cone, cylinder) = cone_and_generator_cylinder(Vector::ZERO);
    let half = 40.0;
    let within = BoundingBox::new(
        Point::new(-half, -half, -half),
        Point::new(half, half, half),
    );
    let result = marching_intersection(&cone, &cylinder, Some(&within), tol);
    assert_eq!(*result.completeness(), Completeness::Sampled);
    let guessed = marching_intersection(&cone, &cylinder, None, tol);
    let reach = |result: &SurfaceSurfaceIntersection| {
        let ends = result.curves().iter().flat_map(|piece| {
            let (t0, t1) = piece.curve.bounds();
            [piece.curve.point_at(t0), piece.curve.point_at(t1)]
        });
        ends.map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max)
    };
    assert!(reach(&result) > 2.0 * reach(&guessed));
    for piece in result.curves() {
        let (t0, t1) = piece.curve.bounds();
        let (start, end) = (piece.curve.point_at(t0), piece.curve.point_at(t1));
        if start.distance(end) <= 1e-6 {
            continue;
        }
        for p in [start, end] {
            let on_face = [p.x, p.y, p.z]
                .iter()
                .any(|c| (c.abs() - half).abs() <= 1e-6);
            assert!(on_face, "{p:?} is not on a face of the box");
        }
    }
    assert_eq!(result.curves().len(), guessed.curves().len());
    let curves: Vec<BSplineCurve> = result
        .curves()
        .iter()
        .filter_map(|piece| match &piece.curve {
            Curve::BSpline(curve) => Some(curve.clone()),
            _ => None,
        })
        .collect();
    assert_on_both(&curves, &cone, &cylinder);
}

#[test]
fn test_marching_within_a_box_seeds_where_the_guess_does_not_reach() {
    // A plane across the extrusion of a circle meets it along two lines
    // parallel to the extrusion. Asked for 1000 along them, far beyond the
    // guessed seed window, the march finds both there.
    let tol = Tolerance::DEFAULT;
    let profile = crate::Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let extrusion = crate::ExtrusionSurface::new(profile.into(), Vector::Z).unwrap();
    let plane = crate::Plane::new(Point::new(0.5, 0.0, 0.0), Vector::X).unwrap();
    let within = BoundingBox::new(Point::new(-2.0, -2.0, 1000.0), Point::new(2.0, 2.0, 1004.0));
    let result = marching_intersection(&plane, &extrusion, Some(&within), tol);
    assert_eq!(*result.completeness(), Completeness::Sampled);
    assert_eq!(result.curves().len(), 2);
    for piece in result.curves() {
        let (t0, t1) = piece.curve.bounds();
        for p in [piece.curve.point_at(t0), piece.curve.point_at(t1)] {
            assert!((1000.0 - 1e-6..=1004.0 + 1e-6).contains(&p.z), "{p:?}");
        }
    }
}

#[test]
fn test_marching_unbounded_branches_do_not_depend_on_where_the_pair_lies() {
    // Moved 1e6 away from the origin, along the diagonal, the pair has the
    // same branches: nothing in marching is fixed in space.
    let tol = Tolerance::DEFAULT;
    let (cone, cylinder) = cone_and_generator_cylinder(Vector::ZERO);
    let near = marching_intersection(&cone, &cylinder, None, tol);
    let offset = Vector::new(1.0, 1.0, 1.0) * (1e6 / 3f64.sqrt());
    let (far_cone, far_cylinder) = cone_and_generator_cylinder(offset);
    let far = marching_intersection(&far_cone, &far_cylinder, None, tol);
    assert_eq!(far.curves().len(), near.curves().len());
    assert!(matches!(
        far.completeness(),
        Completeness::Incomplete {
            reason: IncompleteReason::Unbounded,
            ..
        }
    ));
    let curves = marched_curves(&far_cone, &far_cylinder, tol);
    assert_on_both(&curves, &far_cone, &far_cylinder);
}

#[test]
fn test_marching_with_a_bounded_side_stays_sampled() {
    // A bounded side holds the whole intersection: its box catches only
    // runaway steps, so nothing is cut and the result stays sampled.
    use crate::{Plane, Sphere, Torus};
    let tol = Tolerance::DEFAULT;
    let plane = Plane::new(Point::new(0.0, 0.0, 0.5), Vector::Z).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    assert_eq!(
        marching_intersection(&plane, &sphere, None, tol).completeness(),
        &Completeness::Sampled
    );
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let plane = Plane::new(Point::ORIGIN, Vector::new(0.3, 0.0, 1.0)).unwrap();
    assert_eq!(
        marching_intersection(&plane, &torus, None, tol).completeness(),
        &Completeness::Sampled
    );
}

#[test]
fn test_marching_finds_bounded_curves_far_from_the_origin() {
    // Two tori in general position cross in two loops, wherever they lie:
    // a bounded surface bounds the curves, so traces end on its box, not
    // on a box fixed around the origin (#138).
    use crate::Torus;
    let tol = Tolerance::DEFAULT;
    let pair = |offset: Vector| {
        let first = Torus::new(Point::ORIGIN + offset, Vector::Z, 3.0, 1.0).unwrap();
        let axis = Vector::new(1.0, 0.4, 0.3);
        let second = Torus::new(Point::new(2.0, 0.5, 0.2) + offset, axis, 2.5, 0.8).unwrap();
        (first, second)
    };
    let (first, second) = pair(Vector::ZERO);
    let near = marched_curves(&first, &second, tol);
    assert!(!near.is_empty());
    for offset in [1e5, 1e6] {
        let (first, second) = pair(Vector::new(offset, offset, offset));
        let far = marched_curves(&first, &second, tol);
        assert_eq!(far.len(), near.len(), "offset {offset:e}");
        assert_on_both(&far, &first, &second);
    }
}

#[test]
fn test_marching_miss_is_empty() {
    use crate::{Plane, Sphere};
    let tol = Tolerance::DEFAULT;
    let plane = Plane::new(Point::new(0.0, 0.0, 5.0), Vector::Z).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    assert!(marched_curves(&plane, &sphere, tol).is_empty());
}

fn cylinder_patch(u_range: (f64, f64)) -> crate::geometry::surfaces::BSplineSurface {
    crate::Cylinder::new(Point::ORIGIN, Vector::Z, 1.0)
        .unwrap()
        .to_bspline_patch(u_range, (0.0, 2.0))
        .unwrap()
}

#[test]
fn test_surface_and_its_bspline_form_are_coincident() {
    use crate::Sphere;
    let tol = Tolerance::DEFAULT;
    let sphere = Sphere::new(Point::new(0.3, 0.2, 0.5), 0.8).unwrap();
    let copy = sphere.to_bspline();
    for result in [
        marching_intersection(&sphere, &copy, None, tol),
        marching_intersection(&copy, &sphere, None, tol),
        marching_intersection(&copy, &copy, None, tol),
    ] {
        assert!(result.is_coincident() && !result.is_empty());
        assert!(result.curves().is_empty());
        assert_eq!(result.completeness(), &Completeness::Sampled);
    }
}

/// The region of an incomplete result with one region.
fn only_region(result: &SurfaceSurfaceIntersection) -> SurfaceSurfaceRegion {
    match result.completeness() {
        Completeness::Incomplete {
            reason: IncompleteReason::Unseparated,
            regions,
        } if regions.len() == 1 => regions[0],
        other => panic!("expected one unseparated region, got {other:?}"),
    }
}

#[test]
fn test_patch_lying_on_its_surface_is_incomplete_over_the_patch() {
    use crate::{Cylinder, Plane};
    use std::f64::consts::{PI, TAU};
    let tol = Tolerance::DEFAULT;
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let whole = cylinder_patch((0.0, TAU));
    let result = marching_intersection(&cylinder, &whole, None, tol);
    assert!(!result.is_coincident() && result.curves().is_empty());
    let region = only_region(&result);
    // The patch spans the whole turn: the cylinder's range is the period.
    assert_eq!(region.first_u_range, (0.0, TAU));
    assert_eq!(region.first_v_range, (0.0, 2.0));
    assert_eq!(region.second_u_range, whole.u_bounds());
    // Swapped, the patch is the first surface.
    let region = only_region(&marching_intersection(&whole, &cylinder, None, tol));
    assert_eq!(region.first_u_range, whole.u_bounds());
    assert_eq!(region.second_u_range, (0.0, TAU));
    // A half turn keeps to its range on the cylinder.
    let half = cylinder_patch((0.0, PI));
    let region = only_region(&marching_intersection(&cylinder, &half, None, tol));
    assert!(region.first_u_range.0.abs() < 1e-9 && (region.first_u_range.1 - PI).abs() < 1e-9);
    // A plane against its own bilinear patch.
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let patch = plane.to_bspline_patch((-1.0, 2.0), (0.0, 3.0)).unwrap();
    let region = only_region(&marching_intersection(&plane, &patch, None, tol));
    assert_eq!(
        (region.first_u_range, region.first_v_range),
        ((-1.0, 2.0), (0.0, 3.0))
    );
    assert_eq!(region.min_corner, Point::new(-1.0, 0.0, 0.0));
    assert_eq!(region.max_corner, Point::new(2.0, 3.0, 0.0));
}

#[test]
fn test_crossing_surfaces_are_not_taken_for_coincident() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    // Crossing the patch through its first sample row: the check stops
    // at the first sample off the plane.
    let plane = Plane::new(Point::new(1.0, 0.0, 0.0), Vector::new(1.0, 0.0, 1.0)).unwrap();
    let result = marching_intersection(
        &plane,
        &cylinder_patch((0.0, std::f64::consts::TAU)),
        None,
        tol,
    );
    assert!(!result.is_coincident());
    assert_eq!(result.completeness(), &Completeness::Sampled);
    assert!(!result.curves().is_empty());
}

#[test]
fn test_plane_touching_a_cylinder_patch_traces_a_tangent_ruling() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let patch = cylinder_patch((0.0, std::f64::consts::TAU));
    // Touching along x = 1, y = 0, and 1e-9 inside it, where the two
    // crossings lie 4.5e-5 apart at an angle of 4.5e-5 radians: a touch
    // within confusion.
    for offset in [1.0, 1.0 - 1e-9] {
        let plane = Plane::new(Point::new(offset, 0.0, 0.0), Vector::X).unwrap();
        let result = marching_intersection(&plane, &patch, None, tol);
        assert_eq!(result.curves().len(), 1);
        assert!(result.curves()[0].tangent);
        let Curve::BSpline(curve) = &result.curves()[0].curve else {
            panic!("a numeric curve is a B-spline");
        };
        let (t0, t1) = curve.bounds();
        let mut heights = [curve.point_at(t0).z, curve.point_at(t1).z];
        heights.sort_by(f64::total_cmp);
        assert!(heights[0].abs() < 1e-6 && (heights[1] - 2.0).abs() < 1e-6);
        for k in 0..=8 {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 8.0);
            assert!((p.x - offset).abs() < 1e-7 && p.y.abs() < 1e-6, "{p:?}");
        }
    }
    // Crossing at 0.99, the two curves are not tangent.
    let plane = Plane::new(Point::new(0.99, 0.0, 0.0), Vector::X).unwrap();
    let result = marching_intersection(&plane, &patch, None, tol);
    assert_eq!(result.curves().len(), 2);
    assert!(result.curves().iter().all(|piece| !piece.tangent));
}

/// A half turn of the cylinder of `radius` about z, from `z = 0` up to
/// `height`, as a B-spline.
fn half_cylinder_patch(radius: f64, height: f64) -> crate::BSplineSurface {
    crate::Cylinder::new(Point::ORIGIN, Vector::Z, radius)
        .unwrap()
        .to_bspline_patch((-1.5, 1.5), (0.0, height))
        .unwrap()
}

#[test]
fn test_a_plane_touches_a_cylinder_patch_along_its_ruling_at_any_size() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    for radius in [0.01, 0.1, 1.0, 100.0, 1000.0, 3900.0, 4100.0, 5000.0, 2e4] {
        let patch = half_cylinder_patch(radius, radius);
        let plane = Plane::new(Point::new(radius, 0.0, 0.0), Vector::X).unwrap();
        let result = marching_intersection(&plane, &patch, None, tol);
        assert_eq!(result.curves().len(), 1, "radius {radius}: {result:?}");
        assert!(result.curves()[0].tangent, "radius {radius}");
        let curve = &result.curves()[0].curve;
        let (start, end) = curve.bounds();
        let length = curve.point_at(start).distance(curve.point_at(end));
        assert!(
            (length - radius).abs() <= 1e-6 * radius.max(1.0),
            "radius {radius}: the ruling is {length} long"
        );
    }
}

#[test]
fn test_a_plane_meets_a_low_cylinder_patch_along_its_rulings() {
    // Crossing it at 0.1 from the axis and touching it, over rulings down
    // to a hundredth of the first step's length.
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    for height in [1.0, 0.1, 0.02, 1e-3, 3e-4] {
        let patch = half_cylinder_patch(1.0, height);
        for (plane, tangent) in [
            (Plane::new(Point::new(0.0, 0.1, 0.0), Vector::Y), false),
            (Plane::new(Point::new(1.0, 0.0, 0.0), Vector::X), true),
        ] {
            let result = marching_intersection(&plane.unwrap(), &patch, None, tol);
            let context = format!("height {height}, tangent {tangent}");
            assert_eq!(result.curves().len(), 1, "{context}: {result:?}");
            assert_eq!(result.curves()[0].tangent, tangent, "{context}");
            let curve = &result.curves()[0].curve;
            let (start, end) = curve.bounds();
            let length = curve.point_at(start).distance(curve.point_at(end));
            assert!((length - height).abs() <= 1e-6, "{context}: {length}");
        }
    }
}

#[test]
fn test_a_sphere_touching_a_low_cylinder_patch_touches_it_at_a_point() {
    // The patch around the touch where the two lie within confusion
    // reaches both ends of the lowest strip.
    use crate::Sphere;
    let tol = Tolerance::DEFAULT;
    for height in [0.02, 1e-3, 3e-4] {
        let patch = half_cylinder_patch(1.0, height);
        let sphere = Sphere::new(Point::new(2.0, 0.0, 0.5 * height), 1.0).unwrap();
        let result = marching_intersection(&sphere, &patch, None, tol);
        assert!(result.curves().is_empty(), "height {height}: {result:?}");
        assert_eq!(result.contact_points().len(), 1, "height {height}");
    }
}

#[test]
fn test_sphere_inside_a_cylinder_patch_traces_the_touching_circle() {
    use crate::{Sphere, Torus};
    let tol = Tolerance::DEFAULT;
    let patch = cylinder_patch((0.0, std::f64::consts::TAU));
    let sphere = Sphere::new(Point::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let torus = Torus::new(Point::new(0.0, 0.0, 1.0), Vector::Z, 2.0, 1.0).unwrap();
    for result in [
        marching_intersection(&sphere, &patch, None, tol),
        marching_intersection(&torus, &patch, None, tol),
    ] {
        assert_eq!(result.curves().len(), 1);
        assert!(result.curves()[0].tangent);
        // The touching circle is an interpolant of points found only to
        // within confusion: its fit strays by about 3e-5, which the
        // result reports (#311).
        assert!(result.curves()[0].deviation > tol.confusion);
        assert_eq!(loose_fit_regions(&result), 1);
        let Curve::BSpline(curve) = &result.curves()[0].curve else {
            panic!("a numeric curve is a B-spline");
        };
        let (t0, t1) = curve.bounds();
        assert!(curve.point_at(t0).distance(curve.point_at(t1)) < 1e-9);
        for k in 0..=16 {
            let p = curve.point_at(t0 + (t1 - t0) * k as f64 / 16.0);
            let radius = (p.x * p.x + p.y * p.y).sqrt();
            assert!(
                (radius - 1.0).abs() < 1e-6 && (p.z - 1.0).abs() < 1e-6,
                "{p:?}"
            );
        }
    }
}

#[test]
fn test_sphere_touching_a_cylinder_patch_at_a_point_is_a_contact_point() {
    use crate::Sphere;
    let tol = Tolerance::DEFAULT;
    let patch = cylinder_patch((0.0, std::f64::consts::TAU));
    let sphere = Sphere::new(Point::new(2.0, 0.0, 1.0), 1.0).unwrap();
    let result = marching_intersection(&sphere, &patch, None, tol);
    assert!(result.curves().is_empty());
    assert_eq!(result.contact_points().len(), 1);
    assert!(result.contact_points()[0].distance(Point::new(1.0, 0.0, 1.0)) < 1e-6);
    assert!(!result.is_empty());
}

#[test]
fn test_patches_overlapping_in_part_report_a_region_over_the_overlap() {
    let tol = Tolerance::DEFAULT;
    let first = cylinder_patch((0.0, 3.0));
    let second = cylinder_patch((1.5, 4.5));
    let result = marching_intersection(&first, &second, None, tol);
    assert!(!result.is_coincident());
    let Completeness::Incomplete { reason, regions } = result.completeness() else {
        panic!(
            "expected an incomplete result, got {:?}",
            result.completeness()
        );
    };
    assert_eq!(*reason, IncompleteReason::Unseparated);
    // The overlap is u in [1.5, 3] on both patches.
    assert!(
        regions
            .iter()
            .any(|region| region.first_u_range.0 <= 1.5 + 1e-6
                && region.first_u_range.1 >= 3.0 - 1e-6)
    );
    assert!(result.contact_points().is_empty());
}

/// `surface` moved by `offset`.
fn shifted(
    surface: &crate::geometry::surfaces::BSplineSurface,
    offset: Vector,
) -> crate::geometry::surfaces::BSplineSurface {
    crate::Transformable::transformed(surface, crate::Transform::translation(offset)).unwrap()
}

#[test]
fn test_near_copies_within_confusion_are_coincident() {
    use crate::{Cylinder, Sphere};
    let tol = Tolerance::DEFAULT;
    let sphere = Sphere::new(Point::new(0.3, 0.2, 0.5), 0.8).unwrap();
    let copy = sphere.to_bspline();
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let patch = cylinder_patch((0.0, std::f64::consts::PI));
    for shift in [3e-8, 1e-7] {
        let offset = Vector::new(1.0, 0.5, 0.25).normalized().unwrap() * shift;
        let moved = shifted(&copy, offset);
        for result in [
            marching_intersection(&sphere, &moved, None, tol),
            marching_intersection(&moved, &sphere, None, tol),
            marching_intersection(&copy, &moved, None, tol),
        ] {
            assert!(result.is_coincident(), "shift {shift}");
            assert!(result.curves().is_empty());
        }
        let result = marching_intersection(&cylinder, &shifted(&patch, offset), None, tol);
        assert!(!result.is_coincident() && result.curves().is_empty());
        let region = only_region(&result);
        assert!(region.first_u_range.0.abs() < 1e-6);
        assert!((region.first_u_range.1 - std::f64::consts::PI).abs() < 1e-6);
    }
}

#[test]
fn test_copies_apart_beyond_confusion_are_not_coincident() {
    use crate::Sphere;
    let tol = Tolerance::DEFAULT;
    let sphere = Sphere::new(Point::new(0.3, 0.2, 0.5), 0.8).unwrap();
    let copy = sphere.to_bspline();
    // Equal spheres 1e-5 apart cross in one great circle.
    let offset = Vector::new(1.0, 0.5, 0.25).normalized().unwrap() * 1e-5;
    let result = marching_intersection(&sphere, &shifted(&copy, offset), None, tol);
    assert!(!result.is_coincident());
    assert_eq!(result.completeness(), &Completeness::Sampled);
    assert_eq!(result.curves().len(), 1);
}

/// A flat cubic patch over [0, 1] x [0, 1] in z = 0 with bumps of
/// `height`, alternately up and down, between the lines u = k / 6:
/// each bump is a single basis function of a uniform 24-span knot
/// vector, with zero value and slope on those lines.
fn bumpy_patch(height: f64) -> crate::geometry::surfaces::BSplineSurface {
    // A uniform cubic basis function peaks at 2/3 of its pole.
    let pole_height = 1.5 * height;
    let poles = (0..27)
        .map(|i| {
            let x = if i == 0 {
                0.0
            } else if i == 26 {
                1.0
            } else {
                (i as f64 - 1.0) / 24.0
            };
            let z = if i % 4 == 3 && i <= 23 {
                if (i / 4) % 2 == 0 {
                    pole_height
                } else {
                    -pole_height
                }
            } else {
                0.0
            };
            vec![Point::new(x, 0.0, z), Point::new(x, 1.0, z)]
        })
        .collect();
    let knots = (0..=24).map(|k| k as f64 / 24.0).collect();
    let mut multiplicities = vec![1; 25];
    (multiplicities[0], multiplicities[24]) = (4, 4);
    crate::geometry::surfaces::BSplineSurface::new(
        3,
        1,
        poles,
        knots,
        multiplicities,
        vec![0.0, 1.0],
        vec![2, 2],
        false,
        false,
    )
    .unwrap()
}

#[test]
fn test_bumps_between_the_sample_lines_are_not_coincident() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let flat = Plane::new(Point::ORIGIN, Vector::Z)
        .unwrap()
        .to_bspline_patch((0.0, 1.0), (0.0, 1.0))
        .unwrap();
    for height in [0.1, 1e-3] {
        let bumpy = bumpy_patch(height);
        for k in 0..6 {
            let peak = bumpy.point_at((k as f64 + 0.5) / 6.0, 0.5);
            assert!((peak.z.abs() - height).abs() < 1e-9, "{peak:?}");
        }
        for result in [
            marching_intersection(&flat, &bumpy, None, tol),
            marching_intersection(&bumpy, &flat, None, tol),
        ] {
            assert!(!result.is_coincident());
            // The tall bumps touch the flat patch along the seven
            // lines; the low ones lie flat enough along them that
            // marching may leave part unseparated, but never takes
            // the two for one surface.
            if height == 0.1 {
                assert_eq!(result.curves().len(), 7);
                assert_eq!(result.completeness(), &Completeness::Sampled);
            }
        }
    }
}

/// The tori of the comparison cases where branches of the intersection
/// cross (#139): equal tori about the origin with perpendicular axes, and
/// a tilted torus with its mirror image through `z = 0`.
fn crossing_tori() -> [(crate::Torus, crate::Torus); 2] {
    use crate::{Frame, Torus};
    let torus = |center: Point, z: Vector, x: Vector| {
        Torus::from_frame(Frame::new(center, z, x).unwrap(), 4.0, 1.0).unwrap()
    };
    let (c, s) = (0.3f64.cos(), 0.3f64.sin());
    [
        (
            torus(Point::ORIGIN, Vector::Z, Vector::X),
            torus(Point::ORIGIN, Vector::X, Vector::Y),
        ),
        (
            torus(
                Point::new(0.0, 0.0, 0.7),
                Vector::new(s, 0.0, c),
                Vector::new(c, 0.0, -s),
            ),
            torus(
                Point::new(0.0, 0.0, -0.7),
                Vector::new(-s, 0.0, c),
                Vector::new(c, 0.0, s),
            ),
        ),
    ]
}

/// The exact signed distance from `p` to `torus`, positive outside.
fn torus_signed_distance(torus: &crate::Torus, p: Point) -> f64 {
    let (x, y, height) = torus.frame().local_coordinates(p);
    (x.hypot(y) - torus.major_radius()).hypot(height) - torus.minor_radius()
}

/// Points of the intersection of two tori, independent of marching:
/// where the signed distance to `second` changes sign along 180 circles
/// of `first`, bisected.
fn torus_intersection_samples(first: &crate::Torus, second: &crate::Torus) -> Vec<Point> {
    use std::f64::consts::TAU;
    let signed = |p: Point| torus_signed_distance(second, p);
    let mut samples = Vec::new();
    for i in 0..180 {
        let u = TAU * i as f64 / 180.0;
        let at = |v: f64| first.point_at(u, v);
        let count = 720;
        for j in 0..count {
            let (mut low, mut high) = (
                TAU * j as f64 / count as f64,
                TAU * (j + 1) as f64 / count as f64,
            );
            if signed(at(low)).signum() == signed(at(high)).signum() {
                continue;
            }
            for _ in 0..60 {
                let middle = 0.5 * (low + high);
                if signed(at(middle)).signum() == signed(at(low)).signum() {
                    low = middle;
                } else {
                    high = middle;
                }
            }
            samples.push(at(0.5 * (low + high)));
        }
    }
    samples
}

/// Asserts that every point of `samples` lies within `reach` of `curves`.
fn assert_covered(curves: &[BSplineCurve], samples: &[Point], reach: f64, label: &str) {
    let polyline: Vec<Point> = curves
        .iter()
        .flat_map(|curve| {
            let (t0, t1) = curve.bounds();
            (0..=4000).map(move |k| curve.point_at(t0 + (t1 - t0) * k as f64 / 4000.0))
        })
        .collect();
    let missed = samples
        .iter()
        .filter(|p| polyline.iter().all(|q| q.distance(**p) > reach))
        .count();
    assert_eq!(
        missed,
        0,
        "{label}: {missed} of {} samples uncovered",
        samples.len()
    );
}

#[test]
fn test_marching_traces_every_branch_through_crossings_at_any_confusion() {
    // Where branches cross, the surfaces touch and traces stall: the
    // branches crossing there are seeded from the stall. At a tight
    // confusion the steps also shrink below the fit's coincidence
    // distance next to the crossing (#139).
    for (index, (first, second)) in crossing_tori().into_iter().enumerate() {
        let samples = torus_intersection_samples(&first, &second);
        assert!(samples.len() > 100);
        for confusion in [1e-7, 1e-9] {
            let tol = Tolerance {
                confusion,
                ..Tolerance::DEFAULT
            };
            let curves = marched_curves(&first, &second, tol);
            assert_on_both(&curves, &first, &second);
            assert_covered(
                &curves,
                &samples,
                0.05,
                &format!("pair {index} at {confusion:e}"),
            );
        }
    }
}

#[test]
fn test_marched_curves_lie_within_confusion_of_both_surfaces() {
    // The fit passes cubic Hermite segments through the traced points with
    // their exact tangents, and each step is checked against the segment
    // at its midpoint, so the whole curve, not only the traced points,
    // stays within confusion (#140). An interpolant through the points
    // alone strayed by the chord deviation, a thousand times confusion.
    use crate::{Frame, Torus};
    let first = Torus::from_frame(
        Frame::new(Point::ORIGIN, Vector::Z, Vector::X).unwrap(),
        3.0,
        1.0,
    )
    .unwrap();
    let axis = Vector::new(1.0, 0.4, 0.3);
    let second = Torus::from_frame(
        Frame::new(Point::new(2.0, 0.5, 0.2), axis, axis.cross(Vector::Z)).unwrap(),
        2.5,
        0.8,
    )
    .unwrap();
    for confusion in [1e-7, 1e-9] {
        let tol = Tolerance {
            confusion,
            ..Tolerance::DEFAULT
        };
        let curves = marched_curves(&first, &second, tol);
        assert!(!curves.is_empty());
        let worst = curves
            .iter()
            .flat_map(|curve| {
                let (t0, t1) = curve.bounds();
                (0..=4000).map(move |k| curve.point_at(t0 + (t1 - t0) * k as f64 / 4000.0))
            })
            .map(|p| {
                torus_signed_distance(&first, p)
                    .abs()
                    .max(torus_signed_distance(&second, p).abs())
            })
            .fold(0.0, f64::max);
        assert!(
            worst <= confusion,
            "{worst:e} off at confusion {confusion:e}"
        );
    }
}

#[test]
fn test_without_confused_keeps_the_ends() {
    let p = |x: f64| Point::new(x, 0.0, 0.0);
    let points = vec![p(0.0), p(1.0), p(1.0 + 1e-9), p(2.0), p(2.0 + 1e-9)];
    let tangents = (0..5).map(|k| Vector::new(1.0, 0.0, k as f64)).collect();
    let (kept, tangents) = without_confused(points, tangents, Tolerance::DEFAULT.confusion);
    assert_eq!(kept, vec![p(0.0), p(1.0), p(2.0 + 1e-9)]);
    assert_eq!(
        tangents.iter().map(|t| t.z).collect::<Vec<_>>(),
        vec![0.0, 1.0, 4.0]
    );
}

/// The square `[0, 2]^2` of the plane `z = 0` as a bicubic B-spline of 96
/// uniform spans each way, `S(u, v) = (2u, 2v, z)`, with one bump of
/// height `height` and a twenty-fourth of the square across, its top at
/// `(38/96, 38/96)`: halfway between two lines of the parameter grid
/// seeding marching, which see the sheet flat.
fn bumped_sheet(height: f64) -> crate::geometry::surfaces::BSplineSurface {
    sheet_with_bumps(&[(39, 39, height)])
}

/// The sheet of [`bumped_sheet`] with a bump of height `h` (negative for a
/// dent) topped at `((i - 1) / 96, (j - 1) / 96)` for each `(i, j, h)` of
/// `bumps`.
pub(super) fn sheet_with_bumps(
    bumps: &[(usize, usize, f64)],
) -> crate::geometry::surfaces::BSplineSurface {
    const SPANS: usize = 96;
    // The Greville abscissae of a clamped uniform cubic knot vector.
    let knot = |k: usize| k.clamp(2, SPANS + 2) as f64 - 2.0;
    let abscissa = |i: usize| 2.0 * (knot(i) + knot(i + 1) + knot(i + 2)) / (3.0 * SPANS as f64);
    // A uniform cubic basis function peaks at 2/3 of its pole.
    let poles = (0..SPANS + 3)
        .map(|i| {
            (0..SPANS + 3)
                .map(|j| {
                    let z = bumps
                        .iter()
                        .find(|bump| (bump.0, bump.1) == (i, j))
                        .map_or(0.0, |bump| 2.25 * bump.2);
                    Point::new(abscissa(i), abscissa(j), z)
                })
                .collect()
        })
        .collect();
    let knots: Vec<f64> = (0..=SPANS).map(|k| k as f64 / SPANS as f64).collect();
    let mut multiplicities = vec![1; SPANS + 1];
    (multiplicities[0], multiplicities[SPANS]) = (4, 4);
    crate::geometry::surfaces::BSplineSurface::new(
        3,
        3,
        poles,
        knots.clone(),
        multiplicities.clone(),
        knots,
        multiplicities,
        false,
        false,
    )
    .unwrap()
}

/// Asserts one closed curve on both surfaces, within `radius` of `centre`.
pub(super) fn assert_one_small_loop<A, B>(
    result: &SurfaceSurfaceIntersection,
    a: &A,
    b: &B,
    centre: Point,
    radius: f64,
) where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let curves: Vec<BSplineCurve> = result
        .curves()
        .iter()
        .filter_map(|piece| match &piece.curve {
            Curve::BSpline(curve) => Some(curve.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(curves.len(), 1, "{result:?}");
    assert_closed_on_both(&curves, a, b);
    let (t0, t1) = curves[0].bounds();
    for k in 0..=40 {
        let p = curves[0].point_at(t0 + (t1 - t0) * k as f64 / 40.0);
        assert!(p.distance(centre) < radius, "{p:?}");
    }
}

#[test]
fn test_a_bump_finer_than_the_grid_meets_a_cylinder_in_a_small_loop() {
    use crate::Cylinder;
    let tol = Tolerance::DEFAULT;
    let sheet = bumped_sheet(0.04);
    let peak = sheet.point_at(38.0 / 96.0, 38.0 / 96.0);
    assert!(peak.distance(Point::new(38.0 / 48.0, 38.0 / 48.0, 0.04)) < 1e-12);
    // A cylinder along x, beside the top of the bump, dipping 0.002 into
    // it: the loop lies between the rulings and the circles that seed
    // from the cylinder, and the sheet's grid sees no bump.
    let (radius, beside): (f64, f64) = (0.5, 0.1);
    let height = peak.z - 0.002 + (radius * radius - beside * beside).sqrt();
    let cylinder =
        Cylinder::new(Point::new(0.0, peak.y + beside, height), Vector::X, radius).unwrap();
    for result in [
        marching_intersection(&sheet, &cylinder, None, tol),
        marching_intersection(&cylinder, &sheet, None, tol),
    ] {
        assert_one_small_loop(&result, &sheet, &cylinder, peak, 0.05);
    }
    // The same cylinder as an extrusion, which seeds from both grids alone.
    let circle =
        crate::Circle::new(Point::new(0.0, peak.y + beside, height), Vector::X, radius).unwrap();
    let extrusion = crate::ExtrusionSurface::new(circle.into(), Vector::X).unwrap();
    let result = marching_intersection(&extrusion, &sheet, None, tol);
    assert_one_small_loop(&result, &extrusion, &sheet, peak, 0.05);
}

#[test]
fn test_a_plane_through_a_bump_finer_than_the_grid_finds_the_loop() {
    use crate::Plane;
    let tol = Tolerance::DEFAULT;
    let sheet = bumped_sheet(0.04);
    let peak = sheet.point_at(38.0 / 96.0, 38.0 / 96.0);
    // Tilted a little, so that the pair has no closed form, and too little
    // to reach the sheet itself.
    let plane = Plane::new(
        Point::new(peak.x, peak.y, peak.z - 0.002),
        Vector::new(0.01, 0.0, 1.0),
    )
    .unwrap();
    let result = marching_intersection(&plane, &sheet, None, tol);
    assert_one_small_loop(&result, &plane, &sheet, peak, 0.05);
}

#[test]
fn test_a_plane_cutting_a_small_cap_off_a_torus_finds_the_loop() {
    use crate::{Plane, Torus};
    let tol = Tolerance::DEFAULT;
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    // The plane tangent to the torus at a point of its outer half (where
    // it is convex), between two of its seeding meridians, moved in by
    // 1e-4: a loop of about 0.015 across, between the plane's seeding
    // lines too.
    let (azimuth, tilt) = (7.5f64.to_radians(), 30f64.to_radians());
    let normal = Vector::new(
        tilt.sin() * azimuth.cos(),
        tilt.sin() * azimuth.sin(),
        tilt.cos(),
    );
    let touch = Point::new(3.0 * azimuth.cos(), 3.0 * azimuth.sin(), 0.0) + normal;
    let plane = Plane::new(touch - 1e-4 * normal, normal).unwrap();
    let result = marching_intersection(&torus, &plane, None, tol);
    assert_one_small_loop(&result, &torus, &plane, touch, 0.05);
}

/// The largest distance, over samples of every curve of `result`, between
/// the curve and each surface's point at its curve in parameters.
fn uv_curve_deviation<A, B>(result: &SurfaceSurfaceIntersection, a: &A, b: &B) -> f64
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    use crate::geometry::curves::ParametricCurve2D;
    let mut worst: f64 = 0.0;
    for piece in result.curves() {
        let (Some(first), Some(second)) = (&piece.first_uv_curve, &piece.second_uv_curve) else {
            panic!("a marched curve has both curves in parameters");
        };
        let (t0, t1) = piece.curve.bounds();
        assert_eq!(first.bounds(), (t0, t1));
        assert_eq!(second.bounds(), (t0, t1));
        for k in 0..=2000 {
            let t = t0 + (t1 - t0) * k as f64 / 2000.0;
            let p = piece.curve.point_at(t);
            let (uv1, uv2) = (first.point_at(t), second.point_at(t));
            worst = worst
                .max(a.point_at(uv1.x, uv1.y).distance(p))
                .max(b.point_at(uv2.x, uv2.y).distance(p));
        }
    }
    worst
}

#[test]
fn test_marched_curves_carry_their_curves_in_parameters() {
    use crate::{Cylinder, Frame, Plane, Sphere, Torus};
    let tol = Tolerance::DEFAULT;
    // A cylinder around a sphere's axis, off it: two loops around the
    // seams of both, each closing a period away in u on both surfaces.
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    let cylinder = Cylinder::new(Point::new(0.3, 0.0, 0.0), Vector::Z, 1.0).unwrap();
    let loops = marching_intersection(&sphere, &cylinder, None, tol);
    assert_eq!(loops.curves().len(), 2);
    // Two tori in general position.
    let first = Torus::from_frame(
        Frame::new(Point::ORIGIN, Vector::Z, Vector::X).unwrap(),
        3.0,
        1.0,
    )
    .unwrap();
    let axis = Vector::new(1.0, 0.4, 0.3);
    let second = Torus::from_frame(
        Frame::new(Point::new(2.0, 0.5, 0.2), axis, axis.cross(Vector::Z)).unwrap(),
        2.5,
        0.8,
    )
    .unwrap();
    let tori = marching_intersection(&first, &second, None, tol);
    // A plane through a bump of a B-spline sheet.
    let sheet = bumped_sheet(0.3);
    let plane = Plane::new(Point::new(0.0, 0.0, 0.1), Vector::Z).unwrap();
    let bump = marching_intersection(&plane, &sheet, None, tol);
    // A plane touching a cylinder patch along a ruling: an interpolant.
    let patch = cylinder_patch((0.0, std::f64::consts::TAU));
    let touching_plane = Plane::new(Point::new(1.0, 0.0, 0.0), Vector::X).unwrap();
    let touch = marching_intersection(&touching_plane, &patch, None, tol);
    assert!(touch.curves()[0].tangent);
    for (label, deviation, curves) in [
        (
            "sphere and cylinder",
            uv_curve_deviation(&loops, &sphere, &cylinder),
            loops.curves().len(),
        ),
        (
            "two tori",
            uv_curve_deviation(&tori, &first, &second),
            tori.curves().len(),
        ),
        (
            "plane and bump",
            uv_curve_deviation(&bump, &plane, &sheet),
            bump.curves().len(),
        ),
        (
            "touching plane",
            uv_curve_deviation(&touch, &touching_plane, &patch),
            touch.curves().len(),
        ),
    ] {
        assert!(curves > 0, "{label}");
        // Within the marched curve's own distance to the surfaces, which
        // the steep bump grows along the parameters.
        assert!(deviation < 10.0 * tol.confusion, "{label}: {deviation:e}");
    }
}

#[test]
fn test_marched_curves_report_how_far_they_stray_from_the_surfaces() {
    // A sphere cut by a slanted plane and a cylinder across a torus, at
    // the default tolerance and a coarse one.
    use crate::{Cylinder, Plane, Sphere, Torus};
    let plane = Plane::new(Point::new(0.0, 0.0, 0.5), Vector::new(0.3, 0.0, 1.0)).unwrap();
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 3.0, 1.0).unwrap();
    let cylinder = Cylinder::new(Point::new(3.0, 0.0, 0.0), Vector::X, 0.7).unwrap();
    for tol in [
        Tolerance::DEFAULT,
        Tolerance::new(1e-4, 1e-9, 1e-9).unwrap(),
    ] {
        assert_deviation_bounds_a_dense_sample(&plane, &sphere, tol);
        assert_deviation_bounds_a_dense_sample(&torus, &cylinder, tol);
    }
}

/// Asserts that every curve marched between `first` and `second` strays
/// from them, through its curves in parameters, by no more than its
/// deviation at 401 parameters, or than confusion where the traced points
/// themselves are the farthest.
fn assert_deviation_bounds_a_dense_sample<A, B>(first: &A, second: &B, tol: Tolerance)
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    use crate::geometry::curves::ParametricCurve2D;
    let result = marching_intersection(first, second, None, tol);
    assert!(!result.curves().is_empty());
    for piece in result.curves() {
        let (Some(on_first), Some(on_second)) = (&piece.first_uv_curve, &piece.second_uv_curve)
        else {
            panic!("a marched curve has both curves in parameters")
        };
        let (t0, t1) = piece.curve.bounds();
        let dense = (0..=400)
            .map(|k| {
                let t = t0 + (t1 - t0) * f64::from(k) / 400.0;
                let point = piece.curve.point_at(t);
                let (a, b) = (on_first.point_at(t), on_second.point_at(t));
                let to_first = first.point_at(a.x, a.y).distance(point);
                to_first.max(second.point_at(b.x, b.y).distance(point))
            })
            .fold(0.0, f64::max);
        assert!(0.0 < piece.deviation && piece.deviation < 1e-3);
        assert!(
            dense <= (1.1 * piece.deviation).max(tol.confusion),
            "{dense} {}",
            piece.deviation
        );
    }
}

/// A plane, whose parameters are lengths, through a ring swept by a
/// circle about an axis, whose `u` is an angle: the march finds both
/// circles of the cut at any size, though the two kinds of parameter
/// drift apart in scale with it.
#[test]
fn test_plane_cuts_a_ring_in_two_circles_at_any_size() {
    use crate::{Axis, Circle, Frame, Plane, RevolutionSurface};
    let mut counts = Vec::new();
    for scale in [2f64.powi(-20), 1.0, 2f64.powi(20)] {
        let tol = Tolerance::new(
            Tolerance::DEFAULT.confusion * scale,
            Tolerance::DEFAULT.angular,
            Tolerance::DEFAULT.parametric,
        )
        .unwrap();
        let profile = Circle::from_frame(
            Frame::new(Point::new(3.0 * scale, 0.0, 0.0), Vector::Y, Vector::X).unwrap(),
            0.7 * scale,
        )
        .unwrap();
        let ring =
            RevolutionSurface::new(profile.into(), Axis::new(Point::ORIGIN, Vector::Z).unwrap())
                .unwrap();
        let plane = Plane::new(Point::new(0.0, 0.0, 0.3 * scale), Vector::Z).unwrap();
        let curves = marched_curves(&plane, &ring, tol);
        // The cut circles have radii 3 ± sqrt(0.7² - 0.3²) about the axis.
        let offset = (0.7f64.powi(2) - 0.3f64.powi(2)).sqrt();
        for curve in &curves {
            let (lo, hi) = curve.bounds();
            for k in 0..=8 {
                let p = curve.point_at(lo + (hi - lo) * k as f64 / 8.0);
                let radius = p.x.hypot(p.y) / scale;
                assert!(
                    ((radius - 3.0).abs() - offset).abs() < 1e-5,
                    "a point at radius {radius} at scale {scale:e}"
                );
            }
        }
        counts.push(curves.len());
    }
    assert_eq!(counts, [2, 2, 2]);
}

/// Two cones with one apex at the origin, half-angles 30° and 70°, their
/// axes `apart` degrees apart, each placed at the circle of radius
/// `reference_radius` (0: at the apex).
fn cones_sharing_an_apex(apart: f64, reference_radius: f64) -> (crate::Cone, crate::Cone) {
    let cone = |axis: Vector, half_angle: f64| {
        let half_angle = half_angle.to_radians();
        let center = Point::ORIGIN + axis * (reference_radius / half_angle.tan());
        crate::Cone::new(center, axis, half_angle, reference_radius).unwrap()
    };
    let apart = apart.to_radians();
    (
        cone(Vector::Z, 30.0),
        cone(Vector::new(apart.sin(), 0.0, apart.cos()), 70.0),
    )
}

/// Whether `region` is the point `at`, to within `reach`.
fn region_at(region: &SurfaceSurfaceRegion, at: Point, reach: f64) -> bool {
    region.min_corner.distance(at) <= reach && region.max_corner.distance(at) <= reach
}

#[test]
fn test_cones_sharing_an_apex_march_the_same_lines_whatever_their_reference_radius() {
    let tol = Tolerance::DEFAULT;
    // 90°: four lines; 80°: three, one where the cones touch; 60°: two.
    for (apart, lines, tangent) in [(90.0, 4, 0), (80.0, 3, 1), (60.0, 2, 0)] {
        for reference_radius in [0.0, 1.0] {
            let (first, second) = cones_sharing_an_apex(apart, reference_radius);
            let result = marching_intersection(&first, &second, None, tol);
            let label = format!("{apart}° apart, reference radius {reference_radius}");
            assert_eq!(result.curves().len(), lines, "{label}");
            let touching = result.curves().iter().filter(|c| c.tangent).count();
            assert_eq!(touching, tangent, "{label}");
            for piece in result.curves() {
                // A line through the apex, on both cones.
                let (t0, t1) = piece.curve.bounds();
                let end = piece.curve.point_at(t1);
                let start = piece.curve.point_at(t0);
                let direction = if end.distance(Point::ORIGIN) >= start.distance(Point::ORIGIN) {
                    end - Point::ORIGIN
                } else {
                    start - Point::ORIGIN
                };
                let direction = direction.normalized().unwrap();
                for k in 0..=20 {
                    let p = piece.curve.point_at(t0 + (t1 - t0) * k as f64 / 20.0);
                    let off = (p - Point::ORIGIN).cross(direction).magnitude();
                    assert!(off < 1e-5, "{label}: {p:?} is {off} off the line");
                    assert!(first.project_point(p, tol).distance < 1e-5, "{label}");
                    assert!(second.project_point(p, tol).distance < 1e-5, "{label}");
                }
            }
            // The lines run off to infinity: the result is cut, and no
            // region is left at the apex, every line passing through it.
            let Completeness::Incomplete { reason, regions } = result.completeness() else {
                panic!("{label}: {:?}", result.completeness());
            };
            assert_eq!(*reason, IncompleteReason::Unbounded, "{label}");
            assert!(
                regions.iter().all(|r| !region_at(r, Point::ORIGIN, 0.0)),
                "{label}: {regions:?}"
            );
        }
    }
}

#[test]
fn test_cones_at_their_apex_march_lines_long_enough_to_see() {
    // A cone placed at its apex has no size of its own: the trace box is
    // grown as for a plane, not to a first step around the apex.
    let tol = Tolerance::DEFAULT;
    let (first, second) = cones_sharing_an_apex(90.0, 0.0);
    let result = marching_intersection(&first, &second, None, tol);
    for piece in result.curves() {
        let (t0, t1) = piece.curve.bounds();
        let length = piece.curve.point_at(t0).distance(piece.curve.point_at(t1));
        assert!(length > 1.0, "{length}");
    }
}

#[test]
fn test_without_seeds_around_the_apex_the_lost_apex_is_an_unseparated_region() {
    let tol = Tolerance::DEFAULT;
    for apart in [90.0, 80.0, 60.0] {
        let (first, second) = cones_sharing_an_apex(apart, 0.0);
        let result = marching_without_singular_seeds(&first, &second, tol);
        assert!(result.curves().is_empty(), "{apart}°");
        let Completeness::Incomplete { reason, regions } = result.completeness() else {
            panic!("{apart}°: {:?}", result.completeness());
        };
        assert_eq!(*reason, IncompleteReason::Unseparated, "{apart}°");
        assert_eq!(regions.len(), 1, "{apart}°: {regions:?}");
        assert!(
            region_at(&regions[0], Point::ORIGIN, tol.confusion),
            "{regions:?}"
        );
    }
}

#[test]
fn test_a_plane_through_a_spindle_point_of_a_torus_marches_through_it() {
    // A spindle torus (minor radius above the major one) has no tangent
    // plane at its two points on the axis; a plane through one, across
    // the axis, meets the torus in a curve crossing itself there.
    use crate::{Plane, Torus};
    let tol = Tolerance::DEFAULT;
    let torus = Torus::new(Point::ORIGIN, Vector::Z, 1.0, 2.0).unwrap();
    let spindle = Point::new(0.0, 0.0, 3.0f64.sqrt());
    let plane = Plane::new(spindle, Vector::new(1.0, 0.0, 0.3)).unwrap();
    for result in [
        marching_intersection(&plane, &torus, None, tol),
        marching_intersection(&torus, &plane, None, tol),
    ] {
        assert!(!result.curves().is_empty());
        let nearest = result
            .curves()
            .iter()
            .map(|piece| {
                let (t0, t1) = piece.curve.bounds();
                (0..=4000)
                    .map(|k| piece.curve.point_at(t0 + (t1 - t0) * k as f64 / 4000.0))
                    .map(|p| p.distance(spindle))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(f64::INFINITY, f64::min);
        assert!(nearest < 1e-3, "{nearest}");
        assert!(
            !matches!(result.completeness(), Completeness::Incomplete { .. }),
            "{:?}",
            result.completeness()
        );
    }
}

#[test]
fn test_a_torus_touching_a_sphere_at_its_pole_is_a_contact_point() {
    // At the pole the sphere's parameters give no tangent plane, but its
    // geometry does: the touch is a contact point, not a lost seed.
    use crate::{Sphere, Torus};
    let tol = Tolerance::DEFAULT;
    let sphere = Sphere::new(Point::ORIGIN, 2.0).unwrap();
    let pole = Point::new(0.0, 0.0, 2.0);
    for (major, minor) in [(1.5, 0.5), (3.0, 1.0)] {
        let center = Point::new(0.0, 0.0, 2.0 + major + minor);
        let torus = Torus::new(center, Vector::Y, major, minor).unwrap();
        for result in [
            marching_intersection(&sphere, &torus, None, tol),
            marching_intersection(&torus, &sphere, None, tol),
        ] {
            assert!(result.curves().is_empty());
            assert_eq!(result.contact_points().len(), 1);
            assert!(result.contact_points()[0].distance(pole) <= tol.confusion);
            assert!(matches!(result.completeness(), Completeness::Sampled));
        }
    }
}

/// A plane along a bumpy unit patch: the cut ends on the patch's two
/// boundary curves `x = 0` and `x = 1` at any size, its last step onto
/// one kept however short.
#[test]
fn test_a_cut_along_a_patch_ends_on_its_boundary_curves_at_any_size() {
    use crate::{Plane, Transform, Transformable};
    for scale in [2f64.powi(-20), 1.0, 2f64.powi(20)] {
        let tol = Tolerance::new(
            Tolerance::DEFAULT.confusion * scale,
            Tolerance::DEFAULT.angular,
            Tolerance::DEFAULT.parametric,
        )
        .unwrap();
        let patch = bumpy_patch(0.1)
            .transformed(Transform::scaling(Point::ORIGIN, scale))
            .unwrap();
        let plane = Plane::new(
            Point::new(0.0, 0.2 * scale, 0.0),
            Vector::new(0.3, -1.0, 0.0),
        )
        .unwrap();
        let curves = marched_curves(&plane, &patch, tol);
        assert_eq!(curves.len(), 1, "at scale {scale:e}");
        let (lo, hi) = curves[0].bounds();
        let mut ends = [curves[0].point_at(lo).x, curves[0].point_at(hi).x];
        ends.sort_by(f64::total_cmp);
        assert!(
            ends[0].abs() <= tol.confusion && (ends[1] - scale).abs() <= tol.confusion,
            "ends at x = {:?} at scale {scale:e}",
            ends.map(|x| x / scale)
        );
    }
}

/// A cylinder cut by the extrusion of a line, a plane neither of which
/// bounds the other: the seeding windows are placed on the surfaces, so
/// the cut is one closed ellipse at any size, not pieces of it ended by a
/// window fixed in model units.
#[test]
fn test_a_cylinder_cut_by_a_swept_line_is_one_ellipse_at_any_size() {
    use crate::{Cylinder, ExtrusionSurface, Frame, Line, Transform, Transformable};
    let frame = Frame::new(
        Point::new(1.0, -2.0, 0.5),
        Vector::new(0.3, -0.4, 0.86),
        Vector::new(1.0, 0.2, 0.0),
    )
    .unwrap();
    let cylinder = Cylinder::from_frame(frame, 2.0).unwrap();
    let line = Line::new(frame.origin(), Vector::new(0.3, 0.9, -0.2)).unwrap();
    let wall = ExtrusionSurface::new(line.into(), Vector::new(0.2, -0.1, 1.5)).unwrap();
    for scale in [2f64.powi(-20), 1.0, 2f64.powi(20)] {
        let tol = Tolerance::new(
            Tolerance::DEFAULT.confusion * scale,
            Tolerance::DEFAULT.angular,
            Tolerance::DEFAULT.parametric,
        )
        .unwrap();
        let similarity = Transform::scaling(Point::ORIGIN, scale);
        let cylinder = cylinder.clone().transformed(similarity).unwrap();
        let wall = wall.clone().transformed(similarity).unwrap();
        let result = marching_intersection(&cylinder, &wall, None, tol);
        assert_eq!(
            result.completeness(),
            &Completeness::Sampled,
            "at {scale:e}"
        );
        assert_eq!(result.curves().len(), 1, "at {scale:e}");
        let curve = &result.curves()[0].curve;
        let (t0, t1) = curve.bounds();
        assert!(curve.point_at(t0).distance(curve.point_at(t1)) <= tol.confusion);
    }
}

/// A plane through a generator of a hyperboloid of one sheet cuts it in
/// two lines crossing where the plane touches it: four half-lines from
/// the crossing, the same near the origin and 1e7 away from it. Far away,
/// rounding opens the crossing into a bend a few millionths wide, through
/// which a trace turned from one line onto the other by turns below the
/// free one.
#[test]
fn test_a_plane_through_a_generator_of_a_hyperboloid_ends_its_lines_at_the_crossing_anywhere() {
    use crate::{Axis, ExtrusionSurface, Line, RevolutionSurface, Transform, Transformable};
    let line = Line::new(Point::new(1.0, -2.0, 0.5), Vector::new(0.3, 0.9, -0.2)).unwrap();
    let plane = ExtrusionSurface::new(line.into(), Vector::new(0.2, -0.1, 1.5)).unwrap();
    let hyperboloid =
        RevolutionSurface::new(line.into(), Axis::new(Point::ORIGIN, Vector::Z).unwrap()).unwrap();
    let mut counts = Vec::new();
    for distance in [0.0, 1e7] {
        let moved = Transform::translation(Vector::new(distance, -2.0 * distance, 1.5 * distance));
        let plane = plane.clone().transformed(moved).unwrap();
        let hyperboloid = hyperboloid.clone().transformed(moved).unwrap();
        counts.push(marched_curves(&plane, &hyperboloid, Tolerance::DEFAULT).len());
    }
    assert_eq!(counts, [4, 4]);
}

/// The patch `BSplineSurface::approximate` fits, 6 by 6 cubic poles, to
/// a 9 by 9 grid over `[0, 4]^2` on the wave `z = height + amplitude
/// sin(x + phase) cos(y)`.
fn wave(height: f64, amplitude: f64, phase: f64) -> crate::geometry::surfaces::BSplineSurface {
    let points: Vec<Vec<Point>> = (0..9)
        .map(|i| {
            (0..9)
                .map(|j| {
                    let (x, y) = (0.5 * f64::from(i), 0.5 * f64::from(j));
                    Point::new(x, y, height + amplitude * (x + phase).sin() * y.cos())
                })
                .collect()
        })
        .collect();
    crate::geometry::surfaces::BSplineSurface::approximate(
        &points,
        3,
        3,
        6,
        6,
        crate::PointParametrization::Centripetal,
    )
    .unwrap()
}

/// The largest distance from 200 points of each curve of `result` to the
/// surfaces, as `distances` measures it.
fn farthest_off(result: &SurfaceSurfaceIntersection, distances: impl Fn(Point) -> f64) -> f64 {
    result
        .curves()
        .iter()
        .flat_map(|piece| {
            let (t0, t1) = piece.curve.bounds();
            (0..=200).map(move |k| piece.curve.point_at(t0 + (t1 - t0) * f64::from(k) / 200.0))
        })
        .map(distances)
        .fold(0.0, f64::max)
}

#[test]
fn test_a_looser_tolerance_keeps_every_curve_within_it_of_both_surfaces() {
    // Two waves cross along two curves three units apart, and a sphere
    // cuts the first in one loop. A step's chord deviation was a thousand
    // times confusion: at `1e-3` a whole unit, so a seed within eight units
    // of a traced curve was taken as lying on it, and the second curve was
    // never traced, while the loop was stepped across in a few long
    // chords and fitted 0.7 off the sphere (#311). Steps now keep to a
    // thousandth of the smaller surface's size.
    use crate::Sphere;
    let first = wave(0.0, 1.0, 0.0);
    let second = wave(0.2, 1.0, 1.0);
    let centre = Point::new(2.0, 2.0, 0.0);
    let sphere = Sphere::new(centre, 1.5).unwrap();
    for confusion in [1e-7, 3e-4, 1e-3, 1e-2] {
        let tol = Tolerance {
            confusion,
            ..Tolerance::DEFAULT
        };
        let on_first = |p: Point| first.project_point(p, tol).distance;
        let waves = marching_intersection(&first, &second, None, tol);
        assert_eq!(waves.curves().len(), 2, "two waves at {confusion:e}");
        let off = farthest_off(&waves, |p| {
            on_first(p).max(second.project_point(p, tol).distance)
        });
        assert!(off <= confusion, "two waves at {confusion:e}: {off:e} off");
        let cut = marching_intersection(&first, &sphere, None, tol);
        assert_eq!(cut.curves().len(), 1, "sphere at {confusion:e}");
        let off = farthest_off(&cut, |p| on_first(p).max((p.distance(centre) - 1.5).abs()));
        assert!(off <= confusion, "sphere at {confusion:e}: {off:e} off");
    }
}

/// The number of regions of `result` when it is incomplete for a loose
/// fit (see [`IncompleteReason::LooseFit`]); panics otherwise.
fn loose_fit_regions(result: &SurfaceSurfaceIntersection) -> usize {
    match result.completeness() {
        Completeness::Incomplete {
            reason: IncompleteReason::LooseFit,
            regions,
        } => regions.len(),
        other => panic!("expected a loose fit, got {other:?}"),
    }
}
