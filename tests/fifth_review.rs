//! Answers a fifth architecture review found wrong: the vertex two
//! collinear segments share, and the borders of an offset surface.

use geomcore::prelude::*;
use geomcore::*;

const TOL: Tolerance = Tolerance::DEFAULT;

fn rounded(x: f64, digits: i32) -> f64 {
    let scale = 10f64.powi(digits);
    (x * scale).round() / scale
}

/// #593: a straight edge split at a vertex rounded on export: the two
/// halves meet there, however the rounding tilts them.
#[test]
fn collinear_segments_meet_at_the_vertex_they_share() {
    let mut state = 11u64;
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        2.0 * (state >> 11) as f64 / (1u64 << 53) as f64 - 1.0
    };
    let mut lost = [0; 2];
    for case in 0..8000 {
        let digits = 6 + case % 6;
        let start = [100.0 * next(), 100.0 * next(), 100.0 * next()];
        let along = [next(), next(), next()];
        let (one, two) = (2.0 + 20.0 * next().abs(), 25.0 + 20.0 * next().abs());
        let at = |s: f64| [0, 1, 2].map(|k| rounded(start[k] + s * along[k], digits));
        let [a, b, c] = [at(0.0), at(one), at(two)].map(|p| Point::new(p[0], p[1], p[2]));
        let (first, second) = (
            TrimmedCurve::segment(a, b).unwrap(),
            TrimmedCurve::segment(b, c).unwrap(),
        );
        let found = first.intersect(&second, TOL);
        if !(found.hits().len() == 1 && found.hits()[0].point.distance(b) <= TOL.confusion) {
            lost[0] += 1;
        }
        let [a, b, c] = [a, b, c].map(|p| Point2D::new(p.x, p.y));
        let (first, second) = (
            TrimmedCurve2D::segment(a, b).unwrap(),
            TrimmedCurve2D::segment(b, c).unwrap(),
        );
        let found = first.intersect(&second, TOL);
        if !(found.hits().len() == 1 && found.hits()[0].point.distance(b) <= TOL.confusion) {
            lost[1] += 1;
        }
    }
    assert_eq!(lost, [0, 0]);
}

/// #593: a gap within the confusion between the ends, at any tilt.
#[test]
fn collinear_segments_a_hair_apart_meet() {
    let first = TrimmedCurve::segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0)).unwrap();
    for tilt in [0.0, 1e-9, 1e-3] {
        let gap = |gap: f64| {
            let line = Line::new(Point::new(1.0 + gap, 0.0, 0.0), Vector::new(1.0, tilt, 0.0));
            let second = TrimmedCurve::new(line.unwrap(), 0.0, 1.0).unwrap();
            first.intersect(&second, TOL).hits().len()
        };
        assert_eq!((gap(5e-8), gap(3e-7)), (1, 0), "{tilt}");
    }
}

/// #594: the offset of a wall whose corner is at its seam: the borders of
/// the offset part there, so an end is a minimum of its own.
#[test]
fn an_offset_whose_borders_part_is_open() {
    let profile = BezierCurve::new(
        3,
        vec![
            Point::ORIGIN,
            Point::new(10.0, 10.0, 0.0),
            Point::new(-10.0, 10.0, 0.0),
            Point::ORIGIN,
        ],
    )
    .unwrap();
    let wall = ExtrusionSurface::new(Curve::Bezier(profile), Vector::Z).unwrap();
    assert!(wall.is_u_closed(TOL));
    let offset = OffsetSurface::new(wall, -1.0).unwrap();
    assert!(!offset.is_u_closed(TOL));
    let line = Line::new(Point::new(-1.0, 0.9, 0.0), Vector::new(-1.0, 0.0, 0.0)).unwrap();
    let curve = TrimmedCurve::new(line, 0.0, 1.0).unwrap();
    let found = curve_surface_extrema(&curve, &offset, TOL);
    let half = 0.5f64.sqrt();
    let expected = (1.0 - half).hypot(0.9 - half);
    let closest = found
        .minima()
        .iter()
        .map(|e| e.distance)
        .fold(f64::INFINITY, f64::min);
    assert!(
        (closest - expected).abs() < 1e-9,
        "{closest} for {expected}"
    );
}
