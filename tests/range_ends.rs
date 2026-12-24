//! A curve whose end lies on another shape within confusion meets it
//! there, at any angle: an edge ending on a face or on another edge, its
//! vertex rounded as a file writes it (#595).

use geomcore::prelude::*;
use geomcore::*;
use std::collections::BTreeMap;

const TOL: Tolerance = Tolerance::DEFAULT;
const DECIMALS: i32 = 7;

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn within(&mut self, reach: f64) -> f64 {
        reach * (2.0 * self.unit() - 1.0)
    }

    fn vector(&mut self) -> Vector {
        Vector::new(self.within(1.0), self.within(1.0), self.within(1.0))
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

fn rounded(x: f64) -> f64 {
    let scale = 10f64.powi(DECIMALS);
    (x * scale).round() / scale
}

fn vertex(p: Point) -> Point {
    Point::new(rounded(p.x), rounded(p.y), rounded(p.z))
}

/// Whether `curve` stays within confusion of the other shape, `away` from
/// a point to it, from its start to one of the parameters `found`.
fn meets_at_start(curve: &TrimmedCurve, found: &[f64], away: impl Fn(Point) -> f64) -> bool {
    let start = curve.bounds().0;
    found.iter().any(|&t| {
        (0..=32).all(|k| away(curve.point_at(start + (t - start) * k as f64 / 32.0)) <= 1.01e-7)
    })
}

/// The segment from `p` to `q`, a curve of any kind like the arcs.
fn segment(p: Point, q: Point) -> TrimmedCurve {
    let line = Line::new(p, q - p).unwrap();
    TrimmedCurve::new(Curve::from(line), 0.0, p.distance(q)).unwrap()
}

/// A segment and an arc starting at `p`.
fn curves_from(p: Point, random: &mut Random) -> [(&'static str, TrimmedCurve); 2] {
    let along = random.vector().normalized().unwrap();
    let across = along.cross(random.vector()).normalized().unwrap();
    let radius = 1.0 + 5.0 * random.unit();
    let frame = Frame::new(p - across * radius, along.cross(across), across).unwrap();
    let circle = Circle::from_frame(frame, radius).unwrap();
    [
        (
            "segment",
            segment(p, p + along * (1.0 + 10.0 * random.unit())),
        ),
        (
            "arc",
            TrimmedCurve::new(Curve::from(circle), 0.0, 0.7).unwrap(),
        ),
    ]
}

fn assert_none_lost(lost: &BTreeMap<String, (usize, usize)>) {
    for (pair, (count, missed)) in lost {
        println!("{pair}: {missed} of {count}");
    }
    assert!(
        lost.values()
            .all(|&(count, missed)| count > 100 && missed == 0)
    );
}

#[test]
fn a_curve_ending_on_a_surface_meets_it_there() {
    let mut random = Random(5);
    let mut lost: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for _ in 0..3000 {
        let frame = random.frame();
        let radius = 0.5 + 20.0 * random.unit();
        let (u, v) = (0.3 + 4.0 * random.unit(), random.within(1.3));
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
        for (surface_name, surface) in surfaces {
            let fine = Tolerance {
                confusion: 1e-14,
                ..TOL
            };
            let away = |p: Point| surface.project_point(p, fine).distance;
            let p = vertex(surface.point_at(u, v));
            if away(p) > 0.95 * TOL.confusion {
                continue;
            }
            for (curve_name, curve) in curves_from(p, &mut random) {
                let found = curve.intersect(&surface, TOL);
                let mut at: Vec<f64> = found.hits().iter().map(|h| h.curve_parameter).collect();
                at.extend(found.overlaps().iter().map(|o| o.curve_range.0));
                let entry = lost
                    .entry(format!("{curve_name} {surface_name}"))
                    .or_default();
                entry.0 += 1;
                entry.1 += usize::from(!meets_at_start(&curve, &at, away));
            }
        }
    }
    assert_none_lost(&lost);
}

#[test]
fn a_curve_ending_on_a_curve_meets_it_there() {
    let mut random = Random(9);
    let mut lost: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for _ in 0..3000 {
        let frame = random.frame();
        let radius = 0.5 + 20.0 * random.unit();
        let (x, y) = (frame.x_direction().vector(), frame.y_direction().vector());
        let line = Line::new(frame.origin(), x).unwrap();
        let curves: [(&str, Curve); 3] = [
            ("line", line.into()),
            ("circle", Circle::from_frame(frame, radius).unwrap().into()),
            (
                "ellipse",
                Ellipse::from_frame(frame, radius + 1.0, radius)
                    .unwrap()
                    .into(),
            ),
        ];
        let at = 6.0 * random.unit();
        for (other_name, other) in curves {
            let fine = Tolerance {
                confusion: 1e-14,
                ..TOL
            };
            let away = |p: Point| other.project_point(p, fine).distance;
            let p = vertex(other.point_at(at));
            if away(p) > 0.95 * TOL.confusion {
                continue;
            }
            // In the plane of the other curve, but for the rounding.
            let turn = 6.3 * random.unit();
            let along = x * turn.cos() + y * turn.sin();
            let across = along.cross(x.cross(y));
            let size = 1.0 + 5.0 * random.unit();
            let round = Circle::from_frame(
                Frame::new(p - across * size, along.cross(across), across).unwrap(),
                size,
            )
            .unwrap();
            let in_space = curves_from(p, &mut random);
            let flat = [
                ("flat segment", segment(p, p + along * size)),
                (
                    "flat arc",
                    TrimmedCurve::new(Curve::from(round), 0.0, 0.7).unwrap(),
                ),
            ];
            for (name, curve) in in_space.into_iter().chain(flat) {
                let found = curve.intersect(&other, TOL);
                let mut at: Vec<f64> = found.hits().iter().map(|h| h.first_parameter).collect();
                at.extend(found.overlaps().iter().flat_map(|o| [o.first_range.0]));
                let entry = lost.entry(format!("{name} {other_name}")).or_default();
                entry.0 += 1;
                entry.1 += usize::from(!meets_at_start(&curve, &at, away));
            }
        }
    }
    assert_none_lost(&lost);
}

/// An arc joined to a segment or another arc at a tangent vertex, as a
/// fillet or a slot's end is, on either side.
#[test]
fn tangent_arcs_meet_at_the_vertex_they_share() {
    let mut random = Random(13);
    let mut lost: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    let fine = Tolerance {
        confusion: 1e-14,
        ..TOL
    };
    for _ in 0..3000 {
        let frame = random.frame();
        let (x, y) = (frame.x_direction().vector(), frame.y_direction().vector());
        let p = vertex(frame.origin());
        let arc = |side: Vector, along: Vector, radius: f64| {
            let centre = Frame::new(p - side * radius, along.cross(side), side).unwrap();
            let circle = Circle::from_frame(centre, radius).unwrap();
            TrimmedCurve::new(Curve::from(circle), 0.0, 0.9).unwrap()
        };
        let radius = 0.5 + 10.0 * random.unit();
        let other_radius = radius * (1.2 + 2.0 * random.unit());
        let first = arc(x, y, radius);
        let others = [
            ("segment going on", segment(p, p - y * radius)),
            ("arc going on, same side", arc(x, -y, other_radius)),
            ("arc going on, other side", arc(-x, -y, other_radius)),
            ("arc turning back, same side", arc(x, y, other_radius)),
            ("arc turning back, other side", arc(-x, y, other_radius)),
        ];
        for (name, other) in others {
            let away = |q: Point| other.project_point(q, fine).distance;
            let found = first.intersect(&other, TOL);
            let mut at: Vec<f64> = found.hits().iter().map(|h| h.first_parameter).collect();
            at.extend(found.overlaps().iter().map(|o| o.first_range.0));
            let entry = lost.entry(name.to_string()).or_default();
            entry.0 += 1;
            entry.1 += usize::from(!meets_at_start(&first, &at, away));
        }
    }
    assert_none_lost(&lost);
}
