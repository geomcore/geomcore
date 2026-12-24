//! Conics swept almost in their own plane, and directions too long for
//! their squares to be finite: constructions that used to panic (#601, #604).

use geomcore::prelude::*;
use geomcore::{
    Axis, Axis2D, Circle, Curve, Ellipse, ExtrusionSurface, Frame, Hyperbola, Parabola, Plane,
    Point, Point2D, Tolerance, Vector, Vector2D,
};

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn vector(&mut self) -> Vector {
        Vector::new(
            2.0 * self.unit() - 1.0,
            2.0 * self.unit() - 1.0,
            2.0 * self.unit() - 1.0,
        )
    }
}

#[test]
fn a_conic_swept_almost_in_its_plane_makes_a_surface() {
    let mut random = Random(601);
    for _ in 0..100 {
        let origin = Point::ORIGIN + random.vector() * 10.0;
        let Ok(frame) = Frame::new(origin, random.vector(), random.vector()) else {
            continue;
        };
        let radius = 0.5 + 5.0 * random.unit();
        let conics: [Curve; 4] = [
            Circle::from_frame(frame, radius).unwrap().into(),
            Ellipse::from_frame(frame, radius, radius * 1e-4)
                .unwrap()
                .into(),
            Parabola::from_frame(frame, radius).unwrap().into(),
            Hyperbola::from_frame(frame, radius, 0.3 * radius)
                .unwrap()
                .into(),
        ];
        let angle = std::f64::consts::TAU * random.unit();
        let in_plane = angle.cos() * frame.x_direction() + angle.sin() * frame.y_direction();
        for off_plane in [0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 1.0] {
            let direction = in_plane + off_plane * frame.z_direction();
            for conic in &conics {
                let surface = ExtrusionSurface::new(conic.clone(), direction).unwrap();
                for (u, v) in [(0.3, -1.0), (1.7, 0.0), (-1.1, 2.0)] {
                    let point = surface.point_at(u, v);
                    let found = surface.project_point(point, Tolerance::DEFAULT);
                    assert!(
                        found.point.distance(point) <= 1e-7,
                        "{off_plane:e} {conic:?}: {:e}",
                        found.point.distance(point)
                    );
                }
                // The cut across the direction carries the profile too.
                let across = Plane::new(origin, direction).unwrap();
                let _ = surface.intersect(&across, Tolerance::DEFAULT);
            }
        }
    }
}

#[test]
fn a_direction_too_long_to_measure_is_refused() {
    // Its square overflows, and it was normalized to zero.
    for length in [1e155, 1e200, 1e308] {
        let long = Vector::new(0.6 * length, 0.0, 0.8 * length);
        let circle = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
        assert!(Axis::new(Point::ORIGIN, long).is_err());
        assert!(Frame::new(Point::ORIGIN, long, Vector::X).is_err());
        assert!(Frame::from_z(Point::ORIGIN, long).is_err());
        assert!(Frame::from_axes(Point::ORIGIN, long, Vector::Y, Vector::X).is_err());
        assert!(Axis2D::new(Point2D::ORIGIN, Vector2D::new(length, 0.0)).is_err());
        assert!(Plane::from_coefficients(0.6 * length, 0.0, 0.8 * length, 1.0).is_err());
        assert!(ExtrusionSurface::new(circle.into(), long).is_err());
    }
    assert!(Axis::new(Point::ORIGIN, Vector::Z * 1e150).is_ok());
}
