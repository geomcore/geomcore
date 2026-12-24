//! Two faces that share an edge meet along it, whatever the angle between
//! them, their frames rounded as a file writes them (#598).

use geomcore::prelude::*;
use geomcore::*;
use std::collections::BTreeMap;

const TOL: Tolerance = Tolerance::DEFAULT;

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn vector(&mut self) -> Vector {
        let mut within = || 2.0 * self.unit() - 1.0;
        Vector::new(within(), within(), within())
    }

    fn frame(&mut self) -> Frame {
        loop {
            let origin = Point::ORIGIN + self.vector() * 100.0;
            if let Ok(frame) = Frame::new(origin, self.vector(), self.vector()) {
                return written(
                    frame.origin(),
                    frame.z_direction().vector(),
                    frame.x_direction().vector(),
                );
            }
        }
    }
}

fn rounded(x: f64, decimals: i32) -> f64 {
    let scale = 10f64.powi(decimals);
    (x * scale).round() / scale
}

/// A frame as a file holds it: its origin to 7 decimals, its axes to 12.
fn written(origin: Point, z: Vector, x: Vector) -> Frame {
    let axis = |d: Vector| Vector::new(rounded(d.x, 12), rounded(d.y, 12), rounded(d.z, 12));
    let origin = Point::new(
        rounded(origin.x, 7),
        rounded(origin.y, 7),
        rounded(origin.z, 7),
    );
    Frame::new(origin, axis(z), axis(x)).unwrap()
}

/// The curves of `found` that pass within `reach` of `point`.
fn passing(found: &SurfaceSurfaceIntersection, point: Point, reach: f64) -> usize {
    let passes = |piece: &&IntersectionCurve| {
        let (start, end) = piece.parameter_range;
        let piece = TrimmedCurve::new(piece.curve.clone(), start, end).unwrap();
        piece.project_point(point, TOL).distance <= reach
    };
    found.curves().iter().filter(passes).count()
}

#[test]
fn faces_that_share_an_edge_meet_along_it_once() {
    let mut random = Random(2);
    let mut counts: BTreeMap<&str, (usize, usize, usize)> = BTreeMap::new();
    for _ in 0..80 {
        let frame = random.frame();
        let (o, x, y, z) = (
            frame.origin(),
            frame.x_direction().vector(),
            frame.y_direction().vector(),
            frame.z_direction().vector(),
        );
        let radius = rounded(0.5 + 10.0 * random.unit(), 7);
        let height = rounded(1.0 + 5.0 * random.unit(), 7);
        let u = (3.0 * random.unit(), 3.5 + 2.0 * random.unit());
        let patch = |surface: Surface, u: (f64, f64), v: (f64, f64)| surface.trimmed(u, v).unwrap();
        let top = written(o + z * height, z, x);
        let cylinder = Surface::from(Cylinder::from_frame(frame, radius).unwrap());
        let wall = patch(cylinder.clone(), u, (0.0, height));
        let rim: Vec<Point> = [0.1, 0.5, 0.9]
            .map(|k| wall.point_at(u.0 + k * (u.1 - u.0), height))
            .to_vec();
        // A plane face over `x` and `y`, and one hinged on its border `x = 0`.
        let flat = patch(
            Plane::from_frame(frame).into(),
            (0.0, radius),
            (0.0, height),
        );
        let hinge: Vec<Point> = [0.1, 0.5, 0.9].map(|k| o + y * (k * height)).to_vec();
        let hinged = |angle: f64| {
            let away = x * -angle.cos() + z * angle.sin();
            // Its frame's origin apart from the first's, rounded on its own.
            let plane = Plane::from_frame(written(o - y * 0.37, away.cross(y), away));
            patch(plane.into(), (0.0, radius), (0.37, 0.37 + height))
        };
        let side = written(o + x * radius, x, y);
        let straight: Vec<Point> = [0.1, 0.5, 0.9]
            .map(|k| o + x * radius + z * (k * height))
            .to_vec();
        let joints = [
            (
                "wall and hemisphere",
                wall.clone(),
                patch(
                    Sphere::from_frame(top, radius).unwrap().into(),
                    u,
                    (0.0, 1.5),
                ),
                &rim,
            ),
            (
                "wall and torus",
                wall.clone(),
                patch(
                    Torus::from_frame(top, radius + 1.0, 1.0).unwrap().into(),
                    u,
                    (1.7, std::f64::consts::PI),
                ),
                &rim,
            ),
            (
                "wall and cone",
                wall.clone(),
                patch(
                    Cone::from_frame(top, 0.4, radius).unwrap().into(),
                    u,
                    (0.0, 1.0),
                ),
                &rim,
            ),
            (
                "wall and slight cone",
                wall.clone(),
                patch(
                    Cone::from_frame(top, 0.02, radius).unwrap().into(),
                    u,
                    (0.0, 1.0),
                ),
                &rim,
            ),
            (
                "fillet and plane",
                patch(cylinder.clone(), (0.0, 2.0), (0.0, height)),
                patch(
                    Plane::from_frame(side).into(),
                    (-radius, 0.0),
                    (0.0, height),
                ),
                &straight,
            ),
            (
                "planes at 90 degrees",
                flat.clone(),
                hinged(std::f64::consts::FRAC_PI_2),
                &hinge,
            ),
            ("planes at 5 degrees", flat.clone(), hinged(0.0872), &hinge),
            (
                "planes at 0.1 degree",
                flat.clone(),
                hinged(0.001745),
                &hinge,
            ),
        ];
        for (name, first, second, points) in joints {
            let shared = points.iter().all(|&p| {
                let away = |face: &TrimmedSurface| face.project_point(p, TOL).point.distance(p);
                away(&first) <= 0.9e-7 && away(&second) <= 0.9e-7
            });
            if !shared {
                continue;
            }
            for (one, other) in [(&first, &second), (&second, &first)] {
                let found = one.intersect(other, TOL);
                let entry = counts.entry(name).or_default();
                entry.0 += 1;
                let met = |&p: &Point| passing(&found, p, 1e-2 * radius);
                entry.1 += usize::from(points.iter().any(|p| met(p) == 0));
                entry.2 += usize::from(points.iter().any(|p| met(p) > 1));
            }
        }
    }
    for (name, (count, lost, repeated)) in &counts {
        println!("{name}: lost {lost}, repeated {repeated} of {count}");
    }
    assert!(
        counts
            .values()
            .all(|&(count, lost, repeated)| count >= 100 && lost == 0 && repeated == 0)
    );
}

#[test]
fn a_curve_ending_on_the_edge_of_a_face_meets_it_there() {
    let mut random = Random(7);
    let mut counts: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for _ in 0..1500 {
        let frame = random.frame();
        let radius = 0.5 + 10.0 * random.unit();
        let u = (3.0 * random.unit(), 3.5 + 2.0 * random.unit());
        let faces: [(&str, Surface, (f64, f64)); 5] = [
            ("plane", Plane::from_frame(frame).into(), (0.0, 1.0)),
            (
                "cylinder",
                Cylinder::from_frame(frame, radius).unwrap().into(),
                (0.0, 1.0),
            ),
            (
                "cone",
                Cone::from_frame(frame, 0.4, radius).unwrap().into(),
                (0.0, 1.0),
            ),
            (
                "sphere",
                Sphere::from_frame(frame, radius).unwrap().into(),
                (0.0, 1.0),
            ),
            (
                "torus",
                Torus::from_frame(frame, radius + 1.0, 1.0).unwrap().into(),
                (1.0, 2.0),
            ),
        ];
        for (name, surface, v) in faces {
            let face = surface.trimmed(u, v).unwrap();
            let on_edge = face.point_at(u.0 + random.unit() * (u.1 - u.0), v.1);
            let start = Point::new(
                rounded(on_edge.x, 7),
                rounded(on_edge.y, 7),
                rounded(on_edge.z, 7),
            );
            if start.distance(on_edge) > 0.95e-7 {
                continue;
            }
            let along = random.vector().normalized().unwrap();
            let edge = TrimmedCurve::segment(start, start + along * 2.0).unwrap();
            let found = edge.intersect(&face, TOL);
            // A hit the edge stays within confusion of the face up to.
            let met = |t: f64| {
                (0..=16).all(|k| {
                    let point = edge.point_at(t * f64::from(k) / 16.0);
                    face.project_point(point, TOL).point.distance(point) <= 1.5e-7
                })
            };
            let entry = counts.entry(name).or_default();
            entry.0 += 1;
            entry.1 += usize::from(
                !found.hits().iter().any(|hit| met(hit.curve_parameter))
                    && found.overlaps().is_empty(),
            );
        }
    }
    for (name, (count, lost)) in &counts {
        println!("edge ending on a {name} face: lost {lost} of {count}");
    }
    assert!(
        counts
            .values()
            .all(|&(count, lost)| count > 1000 && lost == 0)
    );
}

#[test]
fn spline_faces_sharing_an_edge_within_confusion_give_a_light_curve() {
    // The rim of a cylinder and its cap 6e-8 above: the gap, all along the
    // edge, was read as an error of the fit, and the edge halved to pieces
    // of a micron (#600).
    let frame = Frame::new(Point::ORIGIN, Vector::Z, Vector::X).unwrap();
    let wall = Cylinder::from_frame(frame, 2.0)
        .unwrap()
        .to_bspline_patch((0.5, 4.0), (0.0, 3.0))
        .unwrap();
    let above = Frame::new(Point::new(0.0, 0.0, 3.0 + 6e-8), Vector::Z, Vector::X).unwrap();
    let cap = Plane::from_frame(above)
        .to_bspline_patch((-3.0, 3.0), (-3.0, 3.0))
        .unwrap();
    let found = wall.intersect(&cap, TOL);
    assert_eq!(found.curves().len(), 1);
    let edge = &found.curves()[0];
    assert!(edge.deviation <= 1e-7);
    let poles = edge
        .curve
        .as_bspline()
        .map_or(0, |curve| curve.poles().len());
    assert!(poles < 2000, "{poles} poles");
}
