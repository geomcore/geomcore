use std::f64::consts::{FRAC_1_SQRT_2, TAU};

use crate::geometry::curves::ParametricCurve;
use crate::{
    BSplineCurve, Circle, Completeness, CurveCurveOverlap, CurveSurfaceOverlap, Cylinder, Frame,
    IncompleteReason, Intersect, Line, Plane, Point, ReversibleCurve, Tolerance, TrimmedCurve,
    Vector,
};

const TOL: Tolerance = Tolerance::DEFAULT;

fn segment(from: Point, to: Point, degree: usize) -> BSplineCurve {
    let poles = if degree == 1 {
        vec![from, to]
    } else {
        vec![
            from,
            Point::new(
                0.5 * (from.x + to.x),
                0.5 * (from.y + to.y),
                0.5 * (from.z + to.z),
            ),
            to,
        ]
    };
    BSplineCurve::new(
        degree,
        poles,
        vec![0.0, 1.0],
        vec![degree as u32 + 1, degree as u32 + 1],
        false,
    )
    .unwrap()
}

fn assert_range(actual: (f64, f64), expected: (f64, f64)) {
    let close = (actual.0 - expected.0).abs() < 1e-6 && (actual.1 - expected.1).abs() < 1e-6;
    assert!(close, "expected {expected:?}, got {actual:?}");
}

/// Asserts the result is incomplete, `Unseparated`, with a region
/// whose curve range holds `range`.
fn assert_unseparated_over<R: std::fmt::Debug>(
    completeness: &Completeness<R>,
    range: (f64, f64),
    curve_range: impl Fn(&R) -> (f64, f64),
) {
    let Completeness::Incomplete { reason, regions } = completeness else {
        panic!("expected an incomplete result, got {completeness:?}");
    };
    assert_eq!(*reason, IncompleteReason::Unseparated);
    assert!(regions.iter().any(|region| {
        let (low, high) = curve_range(region);
        low <= range.0 + 1e-6 && high >= range.1 - 1e-6
    }));
}

#[test]
fn test_planar_bspline_lying_in_a_plane_is_one_overlap() {
    let p = Point::new;
    let poles = vec![
        p(0.0, 0.0, 0.0),
        p(1.0, 2.0, 0.0),
        p(3.0, -1.0, 0.0),
        p(4.0, 1.0, 0.0),
    ];
    let curve = BSplineCurve::new(2, poles, vec![0.0, 0.5, 1.0], vec![3, 1, 3], false).unwrap();
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let result = curve.intersect(&plane, TOL);
    assert!(result.hits().is_empty(), "{:?}", result.hits());
    assert_eq!(
        result.overlaps(),
        &[CurveSurfaceOverlap {
            curve_range: (0.0, 1.0)
        }]
    );
    assert_unseparated_over(result.completeness(), (0.0, 1.0), |r| r.curve_range);
    assert_eq!(
        plane.intersect(&curve, TOL).overlaps(),
        &[CurveSurfaceOverlap {
            curve_range: (0.0, 1.0)
        }]
    );
}

#[test]
fn test_curve_leaving_a_plane_overlaps_only_where_it_lies() {
    // In the plane z = 0 for t in [0, 0.5], rising off it after.
    let p = Point::new;
    let poles = vec![
        p(0.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(3.0, 1.0, 1.0),
    ];
    let curve =
        BSplineCurve::new(1, poles, vec![0.0, 1.0, 2.0, 3.0], vec![2, 1, 1, 2], false).unwrap();
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let result = curve.intersect(&plane, TOL);
    assert_eq!(result.overlaps().len(), 1);
    assert_range(result.overlaps()[0].curve_range, (0.0, 2.0));
    assert!(result.hits().is_empty(), "{:?}", result.hits());
}

#[test]
fn test_straight_bspline_on_a_line_overlaps_in_either_order() {
    let line = Line::new(Point::ORIGIN, Vector::X).unwrap();
    let curve = segment(Point::new(2.0, 0.0, 0.0), Point::new(4.0, 0.0, 0.0), 1);
    let result = curve.intersect(&line, TOL);
    assert!(result.hits().is_empty());
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {:?}", result.overlaps());
    };
    assert_range(overlap.first_range, (0.0, 1.0));
    assert_range(overlap.second_range, (2.0, 4.0));
    assert!(overlap.same_direction);
    assert_unseparated_over(result.completeness(), (0.0, 1.0), |r| r.first_range);

    let result = line.intersect(&curve, TOL);
    assert!(result.hits().is_empty());
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {:?}", result.overlaps());
    };
    assert_range(overlap.first_range, (2.0, 4.0));
    assert_range(overlap.second_range, (0.0, 1.0));
    assert!(overlap.same_direction);
    assert_unseparated_over(result.completeness(), (2.0, 4.0), |r| r.first_range);
}

#[test]
fn test_collinear_bsplines_overlap_where_they_share_the_line() {
    let p = Point::new;
    let first = segment(p(0.0, 0.0, 0.0), p(2.0, 2.0, 2.0), 2);
    let second = segment(p(1.0, 1.0, 1.0), p(3.0, 3.0, 3.0), 1);
    let result = first.intersect(&second, TOL);
    assert!(result.hits().is_empty());
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {:?}", result.overlaps());
    };
    assert_range(overlap.first_range, (0.5, 1.0));
    assert_range(overlap.second_range, (0.0, 0.5));
    assert!(overlap.same_direction);

    let reversed = segment(p(3.0, 3.0, 3.0), p(1.0, 1.0, 1.0), 1);
    let result = first.intersect(&reversed, TOL);
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {:?}", result.overlaps());
    };
    assert_range(overlap.first_range, (0.5, 1.0));
    assert_range(overlap.second_range, (0.5, 1.0));
    assert!(!overlap.same_direction);
}

#[test]
fn test_circle_and_its_bspline_form_overlap_whole() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let copy = circle.to_bspline();
    let result = circle.intersect(&copy, TOL);
    assert!(result.hits().is_empty());
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {:?}", result.overlaps());
    };
    assert_range(overlap.first_range, (0.0, std::f64::consts::TAU));
    assert!(overlap.same_direction);
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let result = copy.intersect(&cylinder, TOL);
    assert!(result.hits().is_empty());
    assert_eq!(result.overlaps().len(), 1);
}

#[test]
fn test_tangent_contact_is_a_hit_not_an_overlap() {
    let p = Point::new;
    let poles = vec![p(0.0, 0.0, 1.0), p(2.0, 0.0, -1.0), p(4.0, 0.0, 1.0)];
    let parabola = BSplineCurve::new(2, poles, vec![0.0, 1.0], vec![3, 3], false).unwrap();
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let result = parabola.intersect(&plane, TOL);
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.hits().len(), 1);
    let line = Line::new(Point::ORIGIN, Vector::X).unwrap();
    let result = parabola.intersect(&line, TOL);
    assert!(result.overlaps().is_empty());
    assert_eq!(result.hits().len(), 1);
}

/// A curve lying on a swept surface it was swept from: the sampled search
/// finds hits all along it, and they are joined into one overlap over the
/// curve's whole range, at any size.
#[test]
fn test_a_profile_lying_on_its_swept_surface_is_one_overlap() {
    use crate::{Axis, ExtrusionSurface, RevolutionSurface, Transform, Transformable};
    let line = Line::new(Point::new(1.0, -2.0, 0.5), Vector::new(0.3, 0.9, -0.2)).unwrap();
    let circle = Circle::new(
        Point::new(1.0, -2.0, 0.5),
        Vector::new(0.3, -0.4, 0.86),
        2.0,
    )
    .unwrap();
    let sweep = Vector::new(0.2, -0.1, 1.5);
    let axis = Axis::new(Point::ORIGIN, Vector::Z).unwrap();
    let line_extrusion = ExtrusionSurface::new(line.into(), sweep).unwrap();
    let circle_extrusion = ExtrusionSurface::new(circle.into(), sweep).unwrap();
    let line_revolution = RevolutionSurface::new(line.into(), axis).unwrap();
    for scale in [2f64.powi(-20), 1.0, 2f64.powi(20)] {
        let tol = Tolerance::new(TOL.confusion * scale, TOL.angular, TOL.parametric).unwrap();
        let resize = Transform::scaling(Point::ORIGIN, scale);
        let line = line.transformed(resize).unwrap();
        let circle = circle.transformed(resize).unwrap();
        for result in [
            line.intersect(&line_extrusion.clone().transformed(resize).unwrap(), tol),
            line.intersect(&line_revolution.clone().transformed(resize).unwrap(), tol),
        ] {
            assert!(result.hits().is_empty(), "scale {scale:e}: {result:?}");
            assert_eq!(
                result.overlaps(),
                &[CurveSurfaceOverlap {
                    curve_range: (f64::NEG_INFINITY, f64::INFINITY)
                }],
                "scale {scale:e}"
            );
            assert_eq!(result.completeness(), &Completeness::Sampled);
        }
        let result = circle.intersect(&circle_extrusion.clone().transformed(resize).unwrap(), tol);
        assert!(result.hits().is_empty(), "scale {scale:e}: {result:?}");
        assert_eq!(result.overlaps().len(), 1, "scale {scale:e}");
        assert_range(
            result.overlaps()[0].curve_range,
            (0.0, std::f64::consts::TAU),
        );
        assert_eq!(result.completeness(), &Completeness::Sampled);
    }
}

/// Circles of several sizes, places and orientations, whose points round
/// differently at the seam.
fn circles() -> impl Iterator<Item = Circle> {
    (0..40).map(|k| {
        let k = f64::from(k);
        let frame = Frame::new(
            Point::new(7.3 * k.sin(), 5.1 * k.cos(), 0.37 * k - 6.0),
            Vector::new(k.cos(), (1.7 * k).sin(), 1.1),
            Vector::new(0.4, 1.3 + (0.6 * k).sin(), (2.3 * k).cos()),
        )
        .unwrap();
        Circle::from_frame(frame, 0.5 + 0.47 * k).unwrap()
    })
}

/// Asserts the overlaps cover the whole of `first`, one after the other,
/// each inside the bounds of `second`, with both curves at one point at
/// the paired ends and halfway.
fn assert_whole_curve_covered<A: ParametricCurve, B: ParametricCurve>(
    first: &A,
    second: &B,
    overlaps: &[CurveCurveOverlap],
    count: usize,
) {
    assert_eq!(overlaps.len(), count, "{overlaps:?}");
    let (low, high) = first.bounds();
    let mut reached = low;
    for overlap in overlaps {
        let (start, end) = overlap.first_range;
        assert!(
            (start - reached).abs() < 1e-6 && end > start,
            "{overlaps:?}"
        );
        reached = end;
        let (second_start, second_end) = overlap.second_range;
        let (second_low, second_high) = second.bounds();
        assert!(second_low <= second_start && second_end <= second_high);
        assert!(second_start < second_end, "{overlaps:?}");
        let paired = if overlap.same_direction {
            [(start, second_start), (end, second_end)]
        } else {
            [(start, second_end), (end, second_start)]
        };
        for (t, s) in paired {
            let apart = first.point_at(t).distance(second.point_at(s));
            assert!(apart <= 2.0 * TOL.confusion, "{apart:e} at {t}, {s}");
        }
    }
    assert!((reached - high).abs() < 1e-6, "{overlaps:?}");
}

#[test]
fn test_an_arc_meeting_the_seam_at_an_end_is_one_overlap() {
    for circle in circles() {
        for (from, to) in [(0.0, 1.3), (-1e-13, 1.3), (-1.3, 0.0), (-1.3, 1e-13)] {
            let arc = TrimmedCurve::new(circle, from, to)
                .unwrap()
                .to_bspline()
                .unwrap();
            let result = arc.intersect(&circle, TOL);
            assert_whole_curve_covered(&arc, &circle, result.overlaps(), 1);
            assert!(result.hits().is_empty(), "{:?}", result.hits());
        }
    }
}

#[test]
fn test_an_arc_across_the_seam_is_one_overlap_on_each_side() {
    for circle in circles() {
        for (from, to) in [(-0.7, 1.1), (-1e-3, 2.0), (1.0, 1.0 + TAU)] {
            let arc = TrimmedCurve::new(circle, from, to)
                .unwrap()
                .to_bspline()
                .unwrap();
            let result = arc.intersect(&circle, TOL);
            assert_whole_curve_covered(&arc, &circle, result.overlaps(), 2);
            assert!(result.hits().is_empty(), "{:?}", result.hits());
            assert_range(
                (
                    result.overlaps()[0].second_range.1,
                    result.overlaps()[1].second_range.0,
                ),
                (TAU, 0.0),
            );
            let backward = arc.reversed();
            let result = backward.intersect(&circle, TOL);
            assert_whole_curve_covered(&backward, &circle, result.overlaps(), 2);
            assert!(result.overlaps().iter().all(|o| !o.same_direction));
        }
    }
}

#[test]
fn test_an_arc_across_the_seam_of_a_periodic_spline_is_split_there() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let whole = circle.to_bspline();
    assert!(whole.is_periodic());
    let arc = TrimmedCurve::new(circle, -0.7, 1.1)
        .unwrap()
        .to_bspline()
        .unwrap();
    let result = arc.intersect(&whole, TOL);
    assert_whole_curve_covered(&arc, &whole, result.overlaps(), 2);
}

/// Two turns of one circle, from a quarter turn past the seam: the seam
/// is crossed twice.
#[test]
fn test_a_spline_wound_twice_round_a_circle_is_split_at_each_crossing() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let corners = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0)];
    let poles: Vec<Point> = (2..=18)
        .map(|k| {
            let (x, y) = corners[k % 4];
            let turned = if k % 8 >= 4 { -1.0 } else { 1.0 };
            Point::new(turned * x, turned * y, 0.0)
        })
        .collect();
    let weights = (0..17)
        .map(|k| if k % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let knots = (0..=8).map(f64::from).collect();
    let spline = BSplineCurve::new_rational(
        2,
        poles,
        weights,
        knots,
        vec![3, 2, 2, 2, 2, 2, 2, 2, 3],
        false,
    )
    .unwrap();
    let result = spline.intersect(&circle, TOL);
    assert_whole_curve_covered(&spline, &circle, result.overlaps(), 3);
}

/// The circle first: the overlaps split at its seam, read as pairs of the
/// arc and the circle, cover the arc too, and the contact at the other end
/// of the circle's seam is not a hit beside them.
#[test]
fn test_a_circle_overlaps_an_arc_of_itself_wherever_its_seam_lies() {
    let cases = [
        ((0.0, 1.3), 1),
        ((-1.3, 0.0), 1),
        ((-0.9, 0.9), 2),
        ((1.5, 3.0), 1),
        ((2.0, 2.0 + TAU), 2),
    ];
    for circle in circles() {
        for ((from, to), count) in cases {
            let arc = TrimmedCurve::new(circle, from, to)
                .unwrap()
                .to_bspline()
                .unwrap();
            for arc in [arc.reversed(), arc] {
                let result = circle.intersect(&arc, TOL);
                let mut swapped: Vec<CurveCurveOverlap> = result
                    .overlaps()
                    .iter()
                    .map(|overlap| CurveCurveOverlap {
                        first_range: overlap.second_range,
                        second_range: overlap.first_range,
                        ..*overlap
                    })
                    .collect();
                swapped.sort_by(|a, b| a.first_range.0.total_cmp(&b.first_range.0));
                assert_whole_curve_covered(&arc, &circle, &swapped, count);
                assert!(result.hits().is_empty(), "{:?}", result.hits());
            }
        }
    }
}

/// The overlap reaches past the arc's end to where the circle parts from it
/// by confusion. Read back a rounding farther, that end lies beyond
/// confusion, and the overlap was dropped.
#[test]
fn test_an_overlap_is_kept_when_its_end_rounds_past_confusion() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    for k in 0..300 {
        let from = 0.1 + 0.0093 * f64::from(k);
        let arc = TrimmedCurve::new(circle, from, from + 2.3)
            .unwrap()
            .to_bspline()
            .unwrap();
        let result = circle.intersect(&arc, TOL);
        let [overlap] = result.overlaps() else {
            panic!("arc from {from}: {:?}", result.overlaps());
        };
        assert_range(overlap.first_range, (from, from + 2.3));
        assert_range(overlap.second_range, (from, from + 2.3));
    }
}

/// An arc shorter than the spacing of the samples along the circle's
/// quarters.
#[test]
fn test_a_circle_overlaps_an_arc_shorter_than_the_sample_spacing() {
    for circle in circles() {
        for (from, width) in [(1.93, 0.09), (0.4, 0.02), (2.6, 0.13), (5.0, 1e-3)] {
            let arc = TrimmedCurve::new(circle, from, from + width)
                .unwrap()
                .to_bspline()
                .unwrap();
            let result = circle.intersect(&arc, TOL);
            let [overlap] = result.overlaps() else {
                panic!("arc from {from}: {:?}", result.overlaps());
            };
            assert_range(overlap.first_range, (from, from + width));
            assert_range(overlap.second_range, (from, from + width));
            assert!(result.hits().is_empty(), "{:?}", result.hits());
        }
    }
}
