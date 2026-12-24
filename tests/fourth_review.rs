//! Answers a fourth architecture review found wrong: turned coplanar
//! faces read apart, and closed forms given up at small angles.

use geomcore::prelude::*;
use geomcore::*;

const TOL: Tolerance = Tolerance::DEFAULT;

/// A rectangle of the plane `z = height` from `corner`, `length` along
/// `angle` and `width` across it.
fn bar(corner: (f64, f64), angle: f64, length: f64, width: f64) -> TrimmedSurface<Surface> {
    let frame = Frame::new(
        Point::new(corner.0, corner.1, 0.0),
        Vector::Z,
        Vector::new(angle.cos(), angle.sin(), 0.0),
    )
    .unwrap();
    TrimmedSurface::new(
        Surface::from(Plane::from_frame(frame)),
        (0.0, length),
        (0.0, width),
    )
    .unwrap()
}

/// The area two bars share, by cutting one with the sides of the other.
fn shared_area(one: &TrimmedSurface<Surface>, other: &TrimmedSurface<Surface>) -> f64 {
    let corners = |s: &TrimmedSurface<Surface>| {
        let ((u0, u1), (v0, v1)) = (s.u_bounds(), s.v_bounds());
        [(u0, v0), (u1, v0), (u1, v1), (u0, v1)].map(|(u, v)| {
            let p = s.point_at(u, v);
            (p.x, p.y)
        })
    };
    let sides = corners(other);
    let mut figure = corners(one).to_vec();
    for k in 0..4 {
        let (a, b) = (sides[k], sides[(k + 1) % 4]);
        let inside = |p: (f64, f64)| (b.0 - a.0) * (p.1 - a.1) - (b.1 - a.1) * (p.0 - a.0);
        let mut cut = Vec::new();
        for i in 0..figure.len() {
            let (p, q) = (figure[i], figure[(i + 1) % figure.len()]);
            let (at_p, at_q) = (inside(p), inside(q));
            if at_p >= 0.0 {
                cut.push(p);
            }
            if at_p * at_q < 0.0 {
                let f = at_p / (at_p - at_q);
                cut.push((p.0 + f * (q.0 - p.0), p.1 + f * (q.1 - p.1)));
            }
        }
        figure = cut;
        if figure.is_empty() {
            return 0.0;
        }
    }
    let n = figure.len();
    0.5 * (0..n)
        .map(|i| {
            let (p, q) = (figure[i], figure[(i + 1) % n]);
            p.0 * q.1 - p.1 * q.0
        })
        .sum::<f64>()
        .abs()
}

/// #589: narrow bars crossing between the samples of either.
#[test]
fn turned_coplanar_faces_overlap_where_they_share_area() {
    let mut state = 7u64;
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let first = bar((0.0, 0.0), 0.0, 1000.0, 10.0);
    let (mut together, mut apart) = (0, 0);
    for _ in 0..2000 {
        let corner = (1400.0 * next() - 200.0, 1000.0 * next() - 500.0);
        let second = bar(
            corner,
            std::f64::consts::TAU * next(),
            1000.0 * next() + 1.0,
            10.0,
        );
        let area = shared_area(&first, &second);
        let found = first.intersect(&second, TOL);
        assert_eq!(found.is_coincident(), area > 1e-3, "{corner:?} {area}");
        assert_eq!(found.completeness(), &Completeness::Complete);
        if area > 1e-3 {
            together += 1
        } else {
            apart += 1
        }
    }
    assert!(together > 300 && apart > 300, "{together} {apart}");
}

/// #589: a turned square standing on a side with one corner.
#[test]
fn turned_coplanar_faces_touching_at_a_corner_give_it() {
    let floor = bar((0.0, -1.0), 0.0, 4.0, 1.0);
    let square = bar((2.0, 0.0), std::f64::consts::FRAC_PI_4, 1.0, 1.0);
    for (one, other) in [(&floor, &square), (&square, &floor)] {
        let found = one.intersect(other, TOL);
        assert!(!found.is_coincident() && found.curves().is_empty());
        let [point] = found.contact_points() else {
            panic!("expected one contact point");
        };
        assert!(point.distance(Point::new(2.0, 0.0, 0.0)) < 1e-9);
    }
}

/// Asserts that a pair keeps its closed form, on both surfaces.
#[track_caller]
fn assert_exact(
    first: &impl ParametricSurface,
    second: &impl ParametricSurface,
    found: SurfaceSurfaceIntersection,
) {
    assert_eq!(found.method(), IntersectionMethod::Exact);
    assert!(found.is_complete() && !found.curves().is_empty());
    for piece in found.curves() {
        let (start, end) = piece.curve.bounds();
        for k in 0..=200 {
            let point = piece
                .curve
                .point_at(start + (end - start) * k as f64 / 200.0);
            for distance in [
                first.project_point(point, TOL).distance,
                second.project_point(point, TOL).distance,
            ] {
                assert!(distance <= 2.0 * TOL.confusion, "{distance}");
            }
        }
    }
}

/// #590
#[test]
fn nearly_parallel_cylinders_keep_their_closed_form() {
    let first = Cylinder::new(Point::ORIGIN, Vector::Z, 10.0).unwrap();
    for angle in [4e-4, 1e-4, 1e-5] {
        let axis = Vector::new(angle, 0.0, 1.0);
        let second = Cylinder::new(Point::new(0.0, 15.0, 0.0), axis, 10.0).unwrap();
        assert_exact(&first, &second, first.intersect(&second, TOL));
    }
}

/// #591
#[test]
fn a_small_sphere_on_a_wide_quadric_keeps_its_closed_form() {
    let sphere = Sphere::new(Point::new(100000.5, 0.0, 0.0), 1.0).unwrap();
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1e5).unwrap();
    assert_exact(&sphere, &cylinder, sphere.intersect(&cylinder, TOL));
    let sphere = Sphere::new(Point::new(150.5, 0.0, 0.0), 2.0).unwrap();
    for half_angle in [0.002, -0.002] {
        let cone = Cone::new(Point::ORIGIN, Vector::Z, half_angle, 150.0).unwrap();
        assert_exact(&sphere, &cone, sphere.intersect(&cone, TOL));
    }
}
