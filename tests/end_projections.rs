//! The closest point of a trimmed shape to a point beside its end or its
//! edge is that end or edge, or nearer, never undefined, however the
//! rounding places the foot about the end (#597).

use geomcore::prelude::*;
use geomcore::*;
use std::collections::BTreeMap;

const TOL: Tolerance = Tolerance::DEFAULT;
const FINE: Tolerance = Tolerance {
    confusion: 1e-15,
    ..Tolerance::DEFAULT
};
const HEIGHTS: [f64; 5] = [0.0, 1e-9, 1e-6, 1e-3, 0.1];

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
                return frame;
            }
        }
    }
}

/// Counts of the projections of each kind, and of the wrong ones.
#[derive(Default)]
struct Wrong(BTreeMap<String, (usize, usize)>);

impl Wrong {
    /// A projection at `distance` when a point of the shape stands at `at_most`.
    fn check(&mut self, name: &str, distance: f64, at_most: f64) {
        let entry = self.0.entry(name.to_string()).or_default();
        entry.0 += 1;
        entry.1 += usize::from(distance.is_nan() || distance > at_most + 1e-9);
    }

    fn assert_none(&self) {
        for (name, (count, wrong)) in &self.0 {
            println!("{name}: {wrong} of {count}");
        }
        assert!(
            self.0
                .values()
                .all(|&(count, wrong)| count > 100 && wrong == 0)
        );
    }
}

#[test]
fn a_point_beside_the_end_of_a_piece_projects_to_it() {
    let mut random = Random(3);
    let mut wrong = Wrong::default();
    for _ in 0..2000 {
        let frame = random.frame();
        let radius = 0.5 + 10.0 * random.unit();
        let first = 6.0 * random.unit();
        let last = first + 0.3 + 2.0 * random.unit();
        let circle = Circle::from_frame(frame, radius).unwrap();
        let line = Line::new(frame.origin(), frame.x_direction().vector()).unwrap();
        let spline = TrimmedCurve::new(Curve::from(circle), 0.1, 6.0)
            .unwrap()
            .to_bspline()
            .unwrap();
        let (low, high) = spline.bounds();
        let inner = (low + 0.2 * (high - low), low + 0.7 * (high - low));
        let range = (first, last);
        let pieces: [(&str, Curve, (f64, f64)); 6] = [
            ("line", line.into(), range),
            ("circle", circle.into(), range),
            (
                "ellipse",
                Ellipse::from_frame(frame, 1.5 * radius, radius)
                    .unwrap()
                    .into(),
                range,
            ),
            (
                "parabola",
                Parabola::from_frame(frame, radius).unwrap().into(),
                range,
            ),
            (
                "hyperbola",
                Hyperbola::from_frame(frame, radius, radius).unwrap().into(),
                (first / 3.0, last / 3.0),
            ),
            ("bspline", spline.into(), inner),
        ];
        for (name, basis, (first, last)) in pieces {
            let piece = TrimmedCurve::new(basis, first, last).unwrap();
            for t in [first, last] {
                let end = piece.point_at(t);
                let along = piece.derivative(t, 1);
                let aside = along.cross(random.vector()).normalized().unwrap();
                for height in HEIGHTS {
                    let point = end + aside * height;
                    let found = piece.project_point(point, TOL);
                    wrong.check(name, found.distance, point.distance(end));
                    // Finer than the coordinates resolve.
                    let found = piece.project_point(point, FINE);
                    wrong.check(name, found.distance, point.distance(end));
                }
            }
        }
    }
    wrong.assert_none();
}

#[test]
fn a_point_beside_the_end_of_a_piece_in_the_plane_projects_to_it() {
    let mut random = Random(4);
    let mut wrong = Wrong::default();
    for _ in 0..2000 {
        let centre = Point2D::new(100.0 * random.unit(), 100.0 * random.unit());
        let direction = Vector2D::new(random.unit() - 0.5, random.unit() - 0.5);
        let radius = 0.5 + 10.0 * random.unit();
        let first = 6.0 * random.unit();
        let last = first + 0.3 + 2.0 * random.unit();
        let pieces: [(&str, Curve2D); 2] = [
            ("line", Line2D::new(centre, direction).unwrap().into()),
            ("circle", Circle2D::new(centre, radius).unwrap().into()),
        ];
        for (name, basis) in pieces {
            let piece = TrimmedCurve2D::new(basis, first, last).unwrap();
            for t in [first, last] {
                let end = piece.point_at(t);
                let along = piece.derivative(t, 1).normalized().unwrap();
                let aside = Vector2D::new(-along.y, along.x);
                for height in HEIGHTS {
                    let point = end + aside * height;
                    let found = piece.project_point(point, TOL);
                    wrong.check(name, found.distance, point.distance(end));
                }
            }
        }
    }
    wrong.assert_none();
}

#[test]
fn a_point_beside_the_edge_of_a_patch_projects_to_it() {
    let mut random = Random(6);
    let mut wrong = Wrong::default();
    for _ in 0..1000 {
        let frame = random.frame();
        let radius = 0.5 + 10.0 * random.unit();
        let (u, v) = (6.0 * random.unit(), random.unit() - 0.5);
        let (u_range, v_range) = ((u, u + 0.3 + 2.0 * random.unit()), (v, v + 0.8));
        let surfaces: [(&str, Surface); 5] = [
            ("plane", Plane::from_frame(frame).into()),
            (
                "cylinder",
                Cylinder::from_frame(frame, radius).unwrap().into(),
            ),
            ("cone", Cone::from_frame(frame, 0.4, radius).unwrap().into()),
            ("sphere", Sphere::from_frame(frame, radius).unwrap().into()),
            (
                "torus",
                Torus::from_frame(frame, radius + 2.0, 1.5).unwrap().into(),
            ),
        ];
        for (name, surface) in surfaces {
            let patch = TrimmedSurface::new(surface, u_range, v_range).unwrap();
            let middle = (0.5 * (u_range.0 + u_range.1), 0.5 * (v_range.0 + v_range.1));
            for (u, v) in [
                (u_range.0, middle.1),
                (u_range.1, middle.1),
                (middle.0, v_range.0),
                (middle.0, v_range.1),
                (u_range.0, v_range.0),
                (u_range.1, v_range.1),
            ] {
                let edge = patch.point_at(u, v);
                let normal = patch.normal(u, v, TOL).unwrap().vector();
                for height in HEIGHTS {
                    let point = edge + normal * height;
                    let found = patch.project_point(point, TOL);
                    wrong.check(name, found.distance, point.distance(edge));
                }
            }
        }
    }
    wrong.assert_none();
}
